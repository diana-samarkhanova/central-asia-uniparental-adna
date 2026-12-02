"""Conditional haploid Wright–Fisher sensitivity for adjacent-period lineage turnover."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from site_turnover import BINS, MARKERS, counts_by_site, marker_data


def advance(freq, effective_size, generations, rng):
    """Independent neutral haploid demes, no migration, mutation or selection."""
    if effective_size is None:
        return freq
    for _ in range(generations):
        freq = rng.multinomial(effective_size,freq)/effective_size
    return freq


def future_profile(freq, site_sizes, rng):
    profile = np.zeros_like(freq)
    for size in site_sizes:
        profile += rng.multinomial(int(size),freq)/size
    return profile/len(site_sizes)


def observed_profile(counts):
    return np.mean(counts/counts.sum(axis=1,keepdims=True),axis=0)


def check_pair(rows,cats,early,late,generation_years,reps,rng,marker):
    groups = []
    for country,ctry in rows.groupby("country",sort=True):
        left = ctry[ctry.period==early]
        right = ctry[ctry.period==late]
        if left.empty or right.empty:
            continue
        first = counts_by_site(left,cats)
        second = counts_by_site(right,cats)
        # Dates are calendar-year BP summaries, in descending temporal order.
        separation = float(left.date_bp.median() - right.date_bp.median())
        generations = max(1,int(np.floor(separation/generation_years+0.5)))
        groups.append((country,first,second,generations,separation))
    if not groups:
        return [],[]
    support = [dict(marker=marker,early=early,late=late,country=c,
                    calls_early=int(a.sum()),calls_late=int(b.sum()),
                    sites_early=len(a),sites_late=len(b),median_gap_years=gap,
                    generations=g) for c,a,b,g,gap in groups]
    results=[]
    # Equal country weights can give a single later cemetery considerable leverage.
    # Reuse identical simulations when comparing the two country support rules.
    support_sets = {
        "all_shared_countries": list(range(len(groups))),
        "two_sites_in_each_period": [j for j,g in enumerate(groups) if min(len(g[1]),len(g[2]))>=2],
    }
    for prior_name,alpha in [("total_half",.5/len(cats)),("jeffreys",.5)]:
        # Two priors expose how much assigning mass to unobserved categories matters.
        baselines = [rng.dirichlet(a.sum(axis=0)+alpha,size=reps) for _,a,_,_,_ in groups]
        for size in [None,100,1000,10000]:
            futures=[]
            for par,(_,_,b,g,_) in zip(baselines,groups):
                terminal = advance(par,size,g,rng)
                futures.append(future_profile(terminal,b.sum(axis=1),rng))
            for rule,idx in support_sets.items():
                subset = [groups[j] for j in idx]
                rec=dict(marker=marker,early=early,late=late,support_rule=rule,
                         countries=len(subset),countries_shared="|".join(g[0] for g in subset),
                         initial_prior=prior_name,alpha_per_category=alpha,
                         transmitting_effective_size="infinity" if size is None else size)
                if not idx:
                    results.append(dict(**rec,location="insufficient_shared_countries"))
                    continue
                left_mean = np.mean([observed_profile(g[1]) for g in subset],axis=0)
                right_mean = np.mean([observed_profile(g[2]) for g in subset],axis=0)
                actual = .5*np.abs(left_mean-right_mean).sum()
                future = np.mean([futures[j] for j in idx],axis=0)
                sim_tv = .5*np.abs(future-left_mean).sum(axis=1)
                lo,med,hi=np.quantile(sim_tv,[.025,.5,.975])
                results.append(dict(**rec,earlier_sites_min=min(len(g[1]) for g in subset),
                                    later_sites_min=min(len(g[2]) for g in subset),
                                    generations_min=min(g[3] for g in subset),
                                    generations_max=max(g[3] for g in subset),
                                    tv_observed=actual,predictive_q025=lo,predictive_median=med,
                                    predictive_q975=hi,location="below" if actual<lo-1e-12 else
                                    ("above" if actual>hi+1e-12 else "inside")))
    return results,support


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=Path("data/derived/central_asia_analysis_input_v1.csv"))
    parser.add_argument("--out",type=Path,default=Path("results/review-reanalysis/turnover"))
    parser.add_argument("--seed",type=int,default=20261202)
    parser.add_argument("--reps",type=int,default=3000)
    parser.add_argument("--generation-years",type=float,default=28)
    args=parser.parse_args()
    if args.generation_years<=0 or args.reps<2:
        raise ValueError("Use positive generation time and at least two simulations.")
    df=pd.read_csv(args.input)
    if df.project_record_id.duplicated().any() or not df.date_bp.notna().all():
        raise ValueError("Expect unique individuals with assigned BP dates.")
    result, support = [],[]
    rng=np.random.default_rng(args.seed)
    for marker,(prefix,col) in MARKERS.items():
        chosen=df[f"{prefix}_called"] & df[col].notna()
        if marker=="Y":
            chosen &= df.molecular_sex.eq("M")
        cells=marker_data(df,marker)
        cells["date_bp"]=df.loc[chosen,"date_bp"].to_numpy()
        cats=sorted(cells.lineage.unique())
        for early,late in zip(BINS,BINS[1:]):
            res,sup=check_pair(cells,cats,early,late,args.generation_years,args.reps,rng,marker)
            result.extend(res); support.extend(sup)
    args.out.mkdir(exist_ok=True,parents=True)
    for entries,name in [(result,"neutral_continuity_grid"),(support,"neutral_continuity_support")]:
        pd.DataFrame(entries).to_csv(args.out/(name+".csv"),index=False,
                                     float_format="%.10g",lineterminator="\n")
    meta=dict(seed=args.seed,replicates_per_scenario=args.reps,generation_years=args.generation_years,
              input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(),
              numpy=np.__version__,pandas=pd.__version__)
    (args.out/"neutral_run.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
