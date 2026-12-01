"""Turnover tests, diversity standardization and within-site haplogroup structure."""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


BINS = [f"B{i}" for i in range(1, 9)]
MARKERS = {"mtDNA": ("mt", "mt_category"), "Y": ("y", "y_category")}


def marker_data(data, marker, subset="all_calls"):
    prefix, category = MARKERS[marker]
    keep = data[f"{prefix}_called"] & data[category].notna()
    if marker == "Y":
        keep &= data["molecular_sex"].eq("M")
    if subset == "kin_representatives":
        keep &= data[f"kin_representative_{prefix}"]
    elif subset == "paired_males":
        keep &= data.molecular_sex.eq("M") & data.mt_called & data.y_called
    elif subset != "all_calls":
        raise ValueError(subset)
    rows = data.loc[keep, ["country", "site_key", "study_key", "analysis_bin", category]].copy()
    rows["period"] = rows.pop("analysis_bin").str.split().str[0]
    rows["lineage"] = rows.pop(category)
    return rows.reset_index(drop=True)


def counts_by_site(rows, lineages):
    counts = pd.crosstab(rows.site_key, rows.lineage)
    return counts.reindex(columns=lineages, fill_value=0).to_numpy()


def holm(values):
    """Control the prespecified family size, including untestable cells as p=1."""
    p = np.asarray(values, dtype=float)
    x = np.where(np.isfinite(p), p, 1.0)
    order = np.argsort(x, kind="stable")
    adjusted = np.empty_like(x)
    adjusted[order] = np.minimum(1, np.maximum.accumulate(x[order] * np.arange(len(x), 0, -1)))
    adjusted[~np.isfinite(p)] = np.nan
    return adjusted


def totals_for_signs(labels, weights, k):
    return np.bincount(labels, weights=weights, minlength=k)


def permuted_contrasts(labels, weights, k, reps, rng):
    perm = rng.permuted(np.broadcast_to(labels, (reps, len(labels))), axis=1)
    dc = np.zeros((reps,k))
    for c in np.unique(labels):
        dc[:,c] = np.sum((perm == c) * weights[None,:], axis=1)
    return dc


def exact_site_contrasts(g, k):
    values = g.code.to_numpy()
    n = len(values)
    first = int(g.early.sum())
    total = np.bincount(values, minlength=k)
    variants = []
    for idx in itertools.combinations(range(n), first):
        c = np.bincount(values[list(idx)], minlength=k)
        variants.append((total-c)/(n-first) - c/first)
    return np.stack(variants)


def turnover_test(rows, early, late, lineages, design, reps, rng):
    pair = rows[rows.period.isin([early,late])].copy()
    pair["early"] = pair.period.eq(early)
    early_sites = set(pair.loc[pair.early,"site_key"])
    late_sites = set(pair.loc[~pair.early,"site_key"])
    shared = early_sites & late_sites
    if design == "repeated_sites":
        pair = pair[pair.site_key.isin(shared)].copy()
    group_key = "site_key" if design == "repeated_sites" else "country"
    counts = pair.groupby("early").size()
    site_ns = pair.groupby("early").site_key.nunique()
    record = dict(early=early, late=late, design=design, shared_sites=len(shared),
                  calls_early=int(counts.get(True,0)), calls_late=int(counts.get(False,0)),
                  sites_early=int(site_ns.get(True,0)),sites_late=int(site_ns.get(False,0)),
                  countries=pair.country.nunique(),varying_exchange_blocks=0,
                  statistic_tv=np.nan, null_mean=np.nan, reference_q025=np.nan,
                  reference_q975=np.nan, p=np.nan, method="no_shared_sites",
                  reference_draws=0, mc_se=np.nan)
    if len(counts) != 2:
        return record
    pair["code"] = pd.Categorical(pair.lineage, categories=lineages).codes
    n = pair.groupby(["period","site_key"]).lineage.transform("size")
    n_sites = pair.groupby("period").site_key.transform("nunique")
    pair["weight"] = np.where(pair.early, -1, 1)/(n*n_sites)
    k = len(lineages)
    observed = .5*np.abs(totals_for_signs(pair.code,pair.weight,k)).sum()
    blocks = [g for _,g in pair.groupby(group_key,sort=True)]
    record["varying_exchange_blocks"] = sum(
        g.code.nunique()>1 and g.weight.nunique()>1 for g in blocks)
    # All assignments of sample positions to periods have equal probability under H0.
    exact_size = math.prod(math.comb(len(g),int(g.early.sum())) for g in blocks)
    if design == "repeated_sites" and exact_size <= 20000:
        contrasts = np.zeros((1,k))
        for g in blocks:
            choices = exact_site_contrasts(g,k)/len(blocks)
            contrasts = (contrasts[:,None,:]+choices[None,:,:]).reshape(-1,k)
        distribution = .5*np.abs(contrasts).sum(axis=1)
        method = "exact"
    else:
        contrasts = np.zeros((reps,k))
        for g in blocks:
            contrasts += permuted_contrasts(g.code.to_numpy(),g.weight.to_numpy(),k,reps,rng)
        distribution = .5*np.abs(contrasts).sum(axis=1)
        method = "monte_carlo"
    extreme = np.count_nonzero(distribution >= observed - 1e-12)
    p = extreme/len(distribution) if method=="exact" else (extreme+1)/(reps+1)
    record.update(statistic_tv=observed,null_mean=distribution.mean(),
                  reference_q025=np.quantile(distribution,.025,method="inverted_cdf"),
                  reference_q975=np.quantile(distribution,.975,method="inverted_cdf"),p=p,method=method,
                  reference_draws=len(distribution),
                  mc_se=0 if method=="exact" else np.sqrt(p*(1-p)/(reps+1)))
    return record


def expected_richness(site_prob):
    """Exact E[r] at all distinct-site efforts with one random called person/site.

    For each lineage, the chance of absence at effort m is the mean product of
    its site-specific absence probabilities over subsets of m different sites.
    """
    sites,k = site_prob.shape
    sums = np.zeros((sites+1,k)); sums[0] = 1
    for j,prob in enumerate(site_prob,1):
        sums[1:j+1] += (1-prob)*sums[:j].copy()
    absent = sums / np.array([math.comb(sites,m) for m in range(sites+1)],dtype=float)[:,None]
    richness = (1-absent).sum(axis=1)
    coverage = np.clip(1-np.diff(richness),0,1)
    return richness,coverage


def interpolate_coverage(richness, coverage, target):
    lo,hi = coverage[1],coverage[-1]
    if target < lo-1e-10 or target > hi+1e-10:
        return np.nan,np.nan,"outside_observed_effort_range"
    m = next(i for i in range(1,len(coverage)) if coverage[i]>=target-1e-10)
    if abs(coverage[m]-target)<1e-10:
        return float(m),richness[m],"interpolated"
    frac = (target-coverage[m-1])/(coverage[m]-coverage[m-1])
    return m-1+frac,richness[m-1]+frac*(richness[m]-richness[m-1]),"interpolated"


def diversity(rows,lineages,effort,target,reps,rng):
    matrix = counts_by_site(rows,lineages)
    n,k = matrix.shape
    prob = matrix/matrix.sum(axis=1,keepdims=True)
    rich,cov = expected_richness(prob)
    record = dict(n_calls=len(rows),n_sites=n,effort_sites=effort,
                  observed_categories=np.count_nonzero(matrix.sum(axis=0)),
                  target_coverage=target, coverage_min_effort1=cov[1] if n>=2 else np.nan,
                  coverage_max_observed=cov[-1] if n>=2 else np.nan)
    if n >= 2:
        matched,s_target,status = interpolate_coverage(rich,cov,target)
    else:
        matched,s_target,status = np.nan,np.nan,"insufficient_sites"
    record.update(matched_effort=matched, richness_at_target_coverage=s_target,coverage_status=status)
    if n<effort:
        return record
    record["expected_richness_at_effort"] = rich[effort]
    record["coverage_at_effort"] = cov[effort] if n>effort else np.nan
    order = rng.permuted(np.broadcast_to(np.arange(n),(reps,n)),axis=1)[:,:effort]
    runif = rng.random((reps,effort))
    cdf = prob.cumsum(axis=1); cdf[:,-1]=1
    calls = (runif[:,:,None] >= cdf[order]).sum(axis=2)
    tallies = np.zeros((reps,k),dtype=int)
    np.add.at(tallies,(np.repeat(np.arange(reps),effort),calls.ravel()),1)
    richness_draws = (tallies>0).sum(axis=1)
    freq = tallies/effort
    log_freq = np.log(np.where(freq>0,freq,1))
    hills = np.exp(-np.sum(freq*log_freq,axis=1))
    record.update(richness_draw_q025=np.quantile(richness_draws,.025),
                  richness_draw_q975=np.quantile(richness_draws,.975),
                  mean_rarefied_hill1=hills.mean(), hill1_draw_q025=np.quantile(hills,.025),
                  hill1_draw_q975=np.quantile(hills,.975))
    return record


def agreement(freq):
    """Within-site same-category probability minus the mean across distinct site pairs."""
    ns = freq.sum(axis=-1)
    nsites = freq.shape[-2]
    q_within = ((freq*(freq-1)).sum(axis=-1)/(ns*(ns-1))).mean(axis=-1)
    proportions = freq/ns[...,None]
    q_between = ((proportions.sum(axis=-2)**2).sum(axis=-1)-
                 (proportions**2).sum(axis=(-2,-1)))/(nsites*(nsites-1))
    return q_within,q_between


def site_agreement(rows,lineages,reps,rng,by_study=False):
    detail, simulations = [], []
    grouping=["country","period","study_key"] if by_study else ["country","period"]
    for block,g in rows.groupby(grouping,sort=True):
        cells = g.groupby("site_key").filter(lambda site: len(site)>=2)
        if cells.site_key.nunique()<2:
            continue
        cells = cells.sort_values("site_key")
        sizes = cells.groupby("site_key").size().to_numpy()
        lab = pd.Categorical(cells.lineage,categories=lineages).codes
        k = len(lineages)
        counts = counts_by_site(cells,lineages)
        qw,qb = agreement(counts)
        splits = np.cumsum(sizes)[:-1]
        sim = np.empty(reps)
        for start in range(0,reps,2500):
            b = min(reps-start,2500)
            seq = rng.permuted(np.broadcast_to(lab,(b,len(lab))),axis=1)
            perm = np.empty((b,len(sizes),k),dtype=np.int32)
            for i,part in enumerate(np.split(seq,splits,axis=1)):
                for cat in range(k):
                    perm[:,i,cat]=(part==cat).sum(axis=1)
            sim_w,sim_b = agreement(perm)
            sim[start:start+b] = sim_w-sim_b
        simulations.append(sim)
        detail.append(dict(**dict(zip(grouping,block)),sites=len(sizes),calls=len(cells),
                           within_match=qw,between_match=qb,excess=qw-qb))
    if not detail:
        return [],{}
    sim = np.mean(simulations,axis=0)
    qw = np.mean([r["within_match"] for r in detail])
    qb = np.mean([r["between_match"] for r in detail])
    p = (np.count_nonzero(sim>=qw-qb-1e-12)+1)/(reps+1)
    return detail,dict(n_strata=len(detail),within_match=qw,between_match=qb,excess=qw-qb,
                       reference_q025=np.quantile(sim,.025),reference_q975=np.quantile(sim,.975),
                       p=p,reference_draws=reps,mc_se=np.sqrt(p*(1-p)/(reps+1)))


def save(rows,path):
    frame = pd.DataFrame.from_records(rows)
    frame.to_csv(path,index=False,float_format="%.10g",lineterminator="\n")
    return frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=Path("data/derived/central_asia_analysis_input_v1.csv"))
    parser.add_argument("--out",type=Path,default=Path("results/review-reanalysis/turnover"))
    parser.add_argument("--reps",type=int,default=9999)
    parser.add_argument("--site-reps",type=int,default=99999)
    parser.add_argument("--seed",type=int,default=20261201)
    args = parser.parse_args()
    data = pd.read_csv(args.input)
    if data.project_record_id.duplicated().any() or data.groupby("site_key").country.nunique().max()!=1:
        raise ValueError("Expected one row per project individual and one country per site.")
    output = args.out; output.mkdir(parents=True,exist_ok=True)
    rng = np.random.default_rng(args.seed)
    turns, rare, sitewise,site_summary=[],[],[],[]
    studywise, study_summary = [], []
    types = {m:sorted(marker_data(data,m).lineage.unique()) for m in MARKERS}
    effort = min(marker_data(data,m,s).groupby("period").site_key.nunique().min()
                 for m in MARKERS for s in ["all_calls","paired_males"])
    for marker,cats in types.items():
        for subset in ["all_calls","kin_representatives","paired_males"]:
            rows = marker_data(data,marker,subset)
            meta = dict(marker=marker,subset=subset)
            if subset != "paired_males":
                for early,late in zip(BINS,BINS[1:]):
                    for design in ["country_sampling_only","repeated_sites"]:
                        result = turnover_test(rows,early,late,cats,design,args.reps,rng)
                        turns.append(dict(**meta,**result))
            # A dedicated stable stream avoids changing the other module's draws.
            site_seed=np.random.SeedSequence([args.seed,1,list(MARKERS).index(marker),
                                              ["all_calls","kin_representatives","paired_males"].index(subset)])
            detail, summary = site_agreement(rows,cats,args.site_reps,np.random.default_rng(site_seed))
            sitewise.extend(dict(**meta,**r) for r in detail)
            site_summary.append(dict(**meta,**summary))
            if subset=="paired_males":
                study_seed=np.random.SeedSequence([args.seed,2,list(MARKERS).index(marker)])
                detail, summary = site_agreement(rows,cats,args.site_reps,
                                                 np.random.default_rng(study_seed),by_study=True)
                studywise.extend(dict(**meta,**r) for r in detail)
                study_summary.append(dict(**meta,**summary))
            if subset != "kin_representatives":
                for period,cell in rows.groupby("period",sort=True):
                    rare.append(dict(**meta,period=period,
                                     **diversity(cell,cats,int(effort),.80,args.reps,rng)))
    turn_df=pd.DataFrame(turns)
    turn_df["p_holm_14"]=turn_df.groupby(["design","subset"]).p.transform(holm)
    turn_df.to_csv(output/"adjacent_nulls.csv",index=False,float_format="%.10g",lineterminator="\n")
    save(rare,output/"standardized_diversity.csv")
    save(sitewise,output/"site_structure_strata.csv")
    d=pd.DataFrame(site_summary)
    d["p_holm_2"]=d.groupby("subset").p.transform(holm)
    d.to_csv(output/"site_structure.csv",index=False,float_format="%.10g",lineterminator="\n")
    save(studywise,output/"site_structure_publication_strata.csv")
    d=pd.DataFrame(study_summary)
    d["p_holm_2"]=holm(d.p)
    d.to_csv(output/"site_structure_publication.csv",index=False,float_format="%.10g",lineterminator="\n")
    manifest=dict(input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(),
                  seed=args.seed,reps=args.reps,site_reps=args.site_reps,exact_limit=20000,site_effort=int(effort),
                  coverage_target=.80,numpy=np.__version__,pandas=pd.__version__)
    (output/"sampling_run.json").write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
