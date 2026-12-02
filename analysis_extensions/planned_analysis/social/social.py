"""Paired lineage contrasts and same-site agreement under the dated stage 5 plan."""
import argparse
import csv
import hashlib
import itertools
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import t

NORTH = {"Kazakhstan", "Kyrgyzstan"}
MT8 = set("ABCDFGYZ")
Y5 = set("CDNOQ")
WINDOWS = {**{f"B{i}": {i} for i in range(1, 9)}, "B1-3": {1, 2, 3}, "B4-8": set(range(4, 9)), "B6-8": {6, 7, 8}, "all": set(range(1, 9))}
MISSING = {"", "..", "n/a", "na", "low.cov"}


def read(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        w = csv.DictWriter(handle, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


class Families:
    def __init__(self):
        self.parents = {}

    def root(self, k):
        if k not in self.parents:
            self.parents[k] = k
        p = self.parents[k]
        if p != k:
            self.parents[k] = self.root(p)
        return self.parents[k]

    def join(self, a, b):
        x, y = sorted([self.root(a), self.root(b)])
        self.parents[y] = x


def details(r, mt, y, msub, ysub):
    r["m"] = mt if re.fullmatch(r"HV|[A-Z]", mt) else ""
    r["y"] = y if re.fullmatch(r"[A-T]", y) and y not in {"F","K","P"} else ""
    r["ms"] = msub if r["m"] and re.fullmatch(r"(?:HV|[A-Z])[0-9]+", msub) else ""
    r["ys"] = ysub if r["y"] and re.fullmatch(r"[A-T][0-9]+[a-z]", ysub) else ""
    return r


def load_cohorts(args):
    src = args.repo / "analysis_extensions/source_lineages"
    sys.path.insert(0, str(src))
    from build import mt_levels, y_levels
    canonical = {"Koken":"Koken","Boz-Barmak":"SITE0103","Berel":"SITE0011","Birlik":"SITE0014","Akbeit I":"SITE0003",
                 "Serekty":"SITE0082","Issyk":"SITE0032","Eleke Sazy":"SITE0024","Koktubek II":"Koktubek"}
    old = read(src / "results/source_lineages.csv")
    cats = {} if args.baseline_only else {r["individual_id"]:r for r in read(args.catalogue)}
    if not args.baseline_only and (len(cats)!=489 or set(cats)!={r["individual_id"] for r in old}):
        raise ValueError("Expected dated AADR catalogue with 489 matching identifiers")
    paper = [] if args.baseline_only else read(args.janno,"\t")
    panels = {} if args.baseline_only else {r["matched_id"]:{"A":"elite","B":"nonelite"}[r["panel"]] for r in read(args.status)}
    families = Families()
    for k,r in cats.items():
        families.join(k, r["kin_component_2d"] or k)
    for r in paper:
        d = r["Relation_Degree"].split(";")
        for other,deg in zip(r["Relation_To"].split(";"),d,strict=True):
            if deg in {"first","second"} and other not in MISSING:
                families.join(r["Poseidon_ID"],other)
    if args.kin_edges:
        for e in read(args.kin_edges):
            if e["degree"] in {"1","2","identical"}:
                families.join(e["id1"],e["id2"])
    base=[]
    for a in old:
        k=a["individual_id"]
        base.append(details(dict(id=k,country=a["country"],p=int(a["analysis_bin"][1]),site=a["site_key"],sex=a["molecular_sex"],
                                 study=a["publication"],status=panels.get(k,""),dup="",family=families.root(k)),a["mt_macro"],a["y_macro"],a["mt_subclade"],a["y_subclade"]))
    if args.baseline_only:
        return {"AADR":base}
    recovered={r["individual_id"]:r for r in read(src/"results/mt_publication_crosswalk.csv") if r["primary_sensitivity_eligible"].lower()=="true"}
    berel={r["source_id"]:r for r in read(args.extra/"berel_published_updates.csv")}
    def yparse(call):
        token=re.split(r"[ (]",call.strip(),maxsplit=1)[0]
        # A bare terminal SNP retains only its published macro category.
        return y_levels(token,token)[:2]
    corrected=[]
    for original in base:
        r=original.copy()
        k=r["id"]
        m,ms=r["m"],r["ms"]
        y,ys=r["y"],r["ys"]
        if k in recovered:
            m,ms,_=mt_levels(recovered[k]["mt_publication_reported"])
        if k in berel:
            r["sex"]=berel[k]["sex"]
            y,ys=yparse(berel[k]["y_call"])
        corrected.append(details(r,m,y,ms,ys))
    added=[]
    for a in read(args.extra/"additional_marker_records.csv"):
        k=a["source_id"]
        p=1+sum(float(a["year_center"])>=bound for bound in (-2500,-1800,-900,-200,301,651,1001))
        m,ms,_=mt_levels(a["mt_call"])
        y,ys=yparse(a["y_call"])
        added.append(details(dict(id=k,country=a["country"],p=p,site=canonical.get(a["site"],a["site"]),sex=a["sex"],
                                  study=a["publication"],status=panels.get(k,""),dup=a["possible_aadr_duplicate"]),m,y,ms,ys))
    for r in base+corrected+added:
        r["family"]=families.root(r["id"])
    if len(added)!=65 or len({r["id"] for r in base+added})!=554:
        raise ValueError("Expected 65 external records with nonoverlapping IDs")
    clean=[a for a in added if not a["dup"]]
    return {"AADR":base,"same_people_recovered":corrected,"external_only":added,"external_minus_overlap":clean,
            "combined":corrected+added,"combined_minus_overlap":corrected+clean}


def rng(*args):
    seed=int.from_bytes(hashlib.sha256(("stage5-social:"+repr(args)).encode()).digest()[:8],"big")
    return np.random.default_rng(seed)


def paired(dictionary, cohorts, draws):
    output=[]
    for cohort,people in cohorts.items():
        north=[r for r in people if r["country"] in NORTH and r["sex"]=="M"]
        for window, periods in WINDOWS.items():
            subset=[r for r in north if r["p"] in periods]
            for kind in ("CDNOQ","CDNO","not_seen_macro","not_seen_subclade"):
                m,y=("ms","ys") if kind=="not_seen_subclade" else ("m","y")
                valid=[r for r in subset if r[m] and r[y]]
                counts=Counter()
                blocks=defaultdict(lambda:np.zeros(2,dtype=int))
                for r in valid:
                    if kind.startswith("not_seen"):
                        hm=r[m] not in dictionary[m]; hy=r[y] not in dictionary[y]
                    else:
                        hm=r[m] in MT8;hy=r[y] in set(kind)
                    counts[bool(hm),bool(hy)]+=1
                    blocks[r["country"],r["site"]]+=np.array([int(hy)-int(hm),1])
                n=len(valid); nsites=len(blocks)
                both=counts[True,True]; mo=counts[True,False]; yo=counts[False,True]
                lo=hi=""
                if nsites>=2:
                    values=np.asarray([blocks[b] for b in sorted(blocks)])
                    w=rng(cohort,window).multinomial(nsites,np.full(nsites,1/nsites),size=draws)
                    total=w@values
                    lo,hi=np.quantile(total[:,0]/total[:,1],[.025,.975],method="linear")
                output.append(dict(cohort=cohort,window=window,comparison=kind,eligible_male_records=len(subset),paired_men=n,sites=nsites,both=both,mt_only=mo,y_only=yo,neither=counts[False,False],
                                   mt_hits=both+mo,y_hits=both+yo,delta=(yo-mo)/n if n else "",ci_low=lo,ci_high=hi,reason="" if nsites>=2 else "one site; interval unavailable" if nsites else "no classifiable pairs"))
    return output


def site_counts(people):
    by=defaultdict(lambda:defaultdict(list))
    for r in people:
        by[r["country"],r["p"]][r["site"]].append(r)
    return {k:{s:v for s,v in sites.items() if len(v)>=2} for k,sites in by.items()}


def stratum(blocks):
    sites=list(blocks.values())
    n=len(sites)
    stats=[]
    for marker in ("m","y"):
        counts=[Counter(v[marker] for v in s) for s in sites]
        sizes=np.array([len(s) for s in sites])
        within=np.mean([sum(v*(v-1) for v in counts[i].values())/(sizes[i]*(sizes[i]-1)) for i in range(n)])
        between=np.mean([sum(v*counts[j][k] for k,v in counts[i].items())/(sizes[i]*sizes[j]) for i,j in itertools.combinations(range(n),2)])
        stats.extend([within,between])
    return np.array(stats)


def collapse(rows):
    kept={}
    for r in sorted(rows,key=lambda x:x["id"]):
        kept.setdefault(r["family"],r)
    return list(kept.values())


def summarize(groups):
    values=np.mean([stratum(blocks) for blocks in groups],axis=0)
    return [*values,values[0]-values[1],values[2]-values[3],values[2]-values[3]-values[0]+values[1]]


def structure(cohorts, baseline_only):
    report=[]; strata_report=[]; deletion=[]
    for cohort,raw in cohorts.items():
        pairs=[r for r in raw if r["m"] and r["y"] and r["sex"]=="M"]
        for status in (("all",) if baseline_only else ("all","elite","nonelite")):
            filtered=[r for r in pairs if status=="all" or r["status"]==status]
            for sensitivity in (("all_pairs",) if baseline_only else ("all_pairs","one_per_documented_family")):
                data=filtered if sensitivity=="all_pairs" else collapse(filtered)
                cells=site_counts(data)
                for (country,p),sites in sorted(cells.items()):
                    if len(sites)<2: continue
                    v=summarize([sites])
                    strata_report.append(dict(cohort=cohort,status=status,kin=sensitivity,country=country,period=f"B{p}",sites=len(sites),men=sum(map(len,sites.values())),mt_within=v[0],mt_between=v[1],y_within=v[2],y_between=v[3],delta_excess=v[6]))
                for window,periods in WINDOWS.items():
                    for support in (2,3):
                        groups=[(c,s) for (c,p),s in cells.items() if p in periods and len(s)>=support]
                        keys=sorted({(c,site) for c,s in groups for site in s})
                        men=sum(len(r) for c,s in groups for r in s.values())
                        values=summarize([s for c,s in groups]) if groups else [""]*7
                        lo=hi=""; removed=[]
                        if groups:
                            for ck,site in keys:
                                changed=[{k:x for k,x in s.items() if k!=site or ck!=c} for c,s in groups]
                                changed=[s for s in changed if len(s)>=2]
                                if not changed:continue
                                d=summarize(changed)[6]
                                removed.append(d)
                                deletion.append(dict(cohort=cohort,status=status,kin=sensitivity,window=window,min_sites_per_cell=support,
                                    omitted_site_ordinal=keys.index((ck,site))+1,cells_remaining=len(changed),delta_excess=d,all_cells_retained=int(len(changed)==len(groups))))
                            if support==3 and len(removed)==len(keys)>=3:
                                estimates=np.array(removed);n=len(keys)
                                se=np.sqrt((n-1)/n*np.sum((estimates-estimates.mean())**2))
                                margin=t.ppf(.975,n-1)*se
                                lo,hi=values[-1]-margin,values[-1]+margin
                        reason=("" if support==3 else "point and leave-one-site range; CI on stable cells separately") if groups else "no cell with sufficient sites each containing two paired men"
                        report.append(dict(cohort=cohort,status=status,kin=sensitivity,window=window,min_sites_per_cell=support,
                            available_pairs_in_window=sum(r["p"] in periods for r in data),eligible_cells=len(groups),eligible_sites=len(keys),eligible_men=men,
                            mt_within=values[0],mt_between=values[1],y_within=values[2],y_between=values[3],mt_excess=values[4],y_excess=values[5],delta_excess=values[6],
                            jackknife_low=lo,jackknife_high=hi,leave1_low=min(removed) if removed else "",leave1_high=max(removed) if removed else "",reason=reason))
    return report,strata_report,deletion


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("repo","out"):
        p.add_argument("--"+arg,type=Path,required=True)
    p.add_argument("--baseline-only",action="store_true",help="AADR only, unrestricted pairs and all social statuses")
    for arg in ("catalogue","extra","janno","status","kin-edges"):
        p.add_argument("--"+arg,type=Path)
    p.add_argument("--draws",type=int,default=9999)
    a=p.parse_args()
    if not a.baseline_only and not all((a.catalogue,a.extra,a.janno,a.status,a.kin_edges)):
        p.error("The full run requires the catalogue, extra, janno, status and kin-edges inputs")
    a.out.mkdir(exist_ok=True,parents=True)
    cohorts=load_cohorts(a)
    early=[r for r in cohorts["AADR"] if r["p"]<=3 and r["country"] in NORTH]
    dic={}; dictionaries=[]
    for marker in ("m","y","ms","ys"):
        count=Counter(r[marker] for r in early if r[marker] and (marker.startswith("m") or r["sex"]=="M"))
        dic[marker]=set(count)
        for lineage,n in sorted(count.items()):
            dictionaries.append(dict(marker_depth=marker,lineage=lineage,carriers=n,denominator=sum(count.values())))
    save(a.out/"early_reference_dictionary.csv",dictionaries)
    save(a.out/"h2_paired.csv",paired(dic,cohorts,a.draws))
    summary, strata, leaves=structure(cohorts,a.baseline_only)
    save(a.out/"h3_structure.csv",summary); save(a.out/"h3_strata.csv",strata); save(a.out/"h3_omit_site.csv",leaves)
    support=[]
    for name,cohort in cohorts.items():
        for window,periods in WINDOWS.items():
            for region in ("KZ_KG","five_countries"):
                rows=[r for r in cohort if r["p"] in periods and (region=="five_countries" or r["country"] in NORTH)]
                mt=[r for r in rows if r["m"]]
                support.append(dict(cohort=name,region=region,window=window,records=len(rows),countries=len({r["country"] for r in rows}),sites=len({(r["country"],r["site"]) for r in rows}),
                  mt_calls=len(mt),mt8=sum(r["m"] in MT8 for r in mt),y_calls=sum(bool(r["y"]) and r["sex"]=="M" for r in rows),mt_classifiable_sub=sum(bool(r["ms"]) for r in mt),y_classifiable_sub=sum(bool(r["ys"]) and r["sex"]=="M" for r in rows)))
    save(a.out/"cohort_support.csv",support)


if __name__=="__main__":
    main()
