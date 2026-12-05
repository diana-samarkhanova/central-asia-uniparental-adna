"""Rebuild the prespecified-in-code retrospective specification grid from project-coded data."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

# The matrices are small. Single-threaded BLAS avoids thread-start overhead.
for setting in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[setting] = "1"
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / 'analysis'))
from catalogue_counts import check_counts
from statistical_utils import cluster_wild_p, holm_pvalues

EXT = ROOT / "data/comparisons"
REV = ROOT / "data/comparisons"
MARKERS = {"mtDNA": "mt_category", "Y": "y_category"}
FORMS = ("categorical period", "linear year", "cubic B-spline year")
SEED = 20260821


def rng_for(label):
    value = hashlib.sha256(f"{SEED}:{label}".encode()).digest()
    return np.random.default_rng(int.from_bytes(value[:8], "little"))


def load_catalogue():
    data = pd.read_csv(ROOT / "data/derived/central_asia_analysis_input_v1.csv", keep_default_na=False)
    check_counts(n_individuals=len(data))
    if len(data) != data.project_record_id.nunique():
        raise ValueError("Missing or duplicate project record ID")
    assert data.site_key.nunique() == 136 and data.study_key.nunique() == 15
    assert not ((data.y_category != "") & (data.molecular_sex != "M")).any()
    assert (data.mt_called == (data.mt_category != "")).all()
    assert (data.y_called == (data.y_category != "")).all()
    data["year"] = 1950 - data.date_bp
    return data


def build_profiles(data, column, categories):
    records = []
    for (country, site, period), group in data.loc[data[column] != ""].groupby(
            ["country", "site_key", "analysis_bin"], sort=True):
        counts = group[column].value_counts().reindex(categories, fill_value=0).to_numpy()
        records.append(dict(country=country, site=site, period=period.split()[0],
                            year=group.year.mean(), counts=counts, n=len(group),
                            studies="|".join(sorted(group.study_key.unique()))))
    return pd.DataFrame(records)


def indicators(values, levels):
    return (np.asarray(values)[:, None] == np.asarray(levels)[None, :]).astype(float)


def time_design(table, basis):
    if basis == FORMS[0]:
        return indicators(table.period, [f"B{i}" for i in range(2, 9)])
    # Match the upstream convention: standardizer and knots fit on input profiles
    # before dropping singleton countries from the inferential sample.
    x = table.year.to_numpy(float)
    x = (x-x.mean()) / (x.std() or 1.0)
    if basis == FORMS[1]:
        return x[:, None]
    knots = np.quantile(x, np.linspace(0, 1, 4))
    if len(np.unique(knots)) != len(knots):
        raise ValueError("non-unique quantile knots")
    degree = 3
    left = knots[0] - np.arange(degree, 0, -1) * (knots[1]-knots[0])
    right = knots[-1] + np.arange(1, degree+1) * (knots[-1]-knots[-2])
    knots = np.r_[left, knots, right]
    funcs = ((x[:, None] >= knots[:-1]) & (x[:, None] < knots[1:])).astype(float)
    for order in range(1, degree+1):
        k = np.arange(len(knots)-order-1)
        a = (x[:, None]-knots[k])/(knots[k+order]-knots[k])
        b = (knots[k+order+1]-x[:, None])/(knots[k+order+1]-knots[k+1])
        funcs = a*funcs[:, :-1] + b*funcs[:, 1:]
    return funcs[:, :-1]


def model_arrays(table, effect):
    x0 = indicators(table.country, sorted(table.country.unique()))
    x1 = np.column_stack((x0, effect))
    rank0, rank1 = np.linalg.matrix_rank(x0), np.linalg.matrix_rank(x1)
    m0 = np.eye(len(table))-x0@np.linalg.pinv(x0)
    m1 = np.eye(len(table))-x1@np.linalg.pinv(x1)
    clusters = indicators(table.site, sorted(table.site.unique()))
    return m0, m1, clusters, int(rank1-rank0), int(len(table)-rank1)


def wild_test(y, design, signs):
    m0, m1, clusters, eff, resid = design
    residual = m0@y
    s0, s1 = np.square(residual).sum(), np.square(m1@y).sum()
    effect_r2 = (s0-s1)/s0 if s0 > np.finfo(float).eps else np.nan
    f = ((s0-s1)/eff)/(s1/resid) if eff>0 and resid>0 and s1>np.finfo(float).eps else np.nan
    if eff <= 0 or resid < 5 or not np.isfinite(f):
        return effect_r2, f, np.nan, "rank/residual degrees of freedom or zero residual variance"
    if m0.diagonal().min() <= 1e-8:
        return effect_r2, f, np.nan, "unit reduced-model leverage"
    cluster_index = np.argmax(clusters, axis=1)
    p = cluster_wild_p(y, m0, m1, cluster_index, eff, resid, len(signs), None, signs=signs)
    return effect_r2, f, p, ""


def compute_grid(data, draws):
    categories={m:data.loc[data[col]!="",col].value_counts().index.tolist() for m,col in MARKERS.items()}
    subsets=[("baseline","",data),("direct_dates_only","",data.loc[data.direct_date])]
    subsets += [("leave_one_publication_out",s,data.loc[data.study_key!=s]) for s in sorted(data.study_key.unique())]
    bases, results = {}, []
    for scenario, omitted, subset in subsets:
        for marker,column in MARKERS.items():
            full = build_profiles(subset, column, categories[marker])
            for minimum in (1,2,3):
                table = full.loc[full.n>=minimum].copy()
                keep = table.country.map(table.country.value_counts())>=2
                use=table.loc[keep].copy()
                counts=np.vstack(use.counts)
                y=np.sqrt(counts/counts.sum(axis=1)[:,None])
                nsites=use.groupby("site").size()
                for basis in FORMS:
                    effect=time_design(table,basis)[keep]
                    design=model_arrays(use,effect)
                    # Same fitted model must get the same randomization as baseline.
                    sig=(use[["country","site","period"]].to_csv(index=False),y.tobytes(),
                         np.round(design[1],12).tobytes() if basis!=FORMS[0] else b"")
                    key=(marker,minimum,basis)
                    if scenario=="baseline":
                        bases[key]=sig
                    equivalent=sig==bases[key]
                    if equivalent:
                        label=f"stable:{marker}:{minimum}" if basis==FORMS[0] else f"continuous:{marker}:{minimum}:{basis}"
                    elif basis==FORMS[0]:
                        label=f"review_sensitivity:{scenario}:{omitted}:{marker}:{minimum}"
                    else:
                        label=f"review_grid:{scenario}:{omitted}:{marker}:{minimum}:{basis}"
                    signs=rng_for(label).choice((-1.,1.),size=(draws,len(nsites)))
                    r2,f,p,reason=wild_test(y,design,signs)
                    results.append(dict(scenario=scenario,omitted_study=omitted,marker=marker,minimum_calls=minimum,
                        time_basis=basis,people_in_subset=len(subset),marker_calls_in_subset=int((subset[column]!="").sum()),
                        eligible_profiles=len(table),eligible_calls=int(table.n.sum()),analysed_profiles=len(use),
                        analysed_calls=int(use.n.sum()),sites=len(nsites),multiperiod_sites=int((nsites>1).sum()),
                        countries=use.country.nunique(),periods=use.period.nunique(),
                        contributing_studies=len(set("|".join(use.studies).split("|"))),
                        dropped_countries="|".join(sorted(table.loc[~keep,"country"].unique())),
                        effect_df=design[-2],residual_df=design[-1],partial_r2=r2,pseudo_f=f,raw_p=p,
                        wild_draws=draws,reason=reason,rng_label=label,same_model_as_baseline=equivalent))
    frame=pd.DataFrame(results)
    fam=["scenario","omitted_study","minimum_calls","time_basis"]
    assert frame.groupby(fam).size().eq(2).all()
    frame["holm_two_markers"]=frame.groupby(fam)["raw_p"].transform(lambda values: holm_pvalues(values, family_size=2))
    assert len(frame)==306
    return frame


def validate(grid, output):
    stable=pd.read_csv(EXT/"stable_profile_cluster_tests.csv")
    trends=pd.read_csv(EXT/"continuous_time_cluster_tests.csv")
    subset=pd.read_csv(REV/"sensitivities_cluster_tests.csv",keep_default_na=False)
    refs=[]
    for row in pd.concat([stable,trends]).to_dict("records"):
        refs.append(("v4 stable/trend", "baseline", "",row["marker"],row["minimum_calls"],row["effect"],
                     row["n_analyzed_profiles"],row["n_sites"],row["df_effect"],row["df_resid"],row["partial_r2"],row["raw_cluster_wild_p"]))
    for r in subset.to_dict("records"):
        refs.append(("v4.3 subsets",r["scenario"],r["excluded_publication"],r["marker"],r["minimum_calls"],FORMS[0],
                     r["n_analyzed_profiles"],r["n_sites"],r["df_effect"],r["df_resid"],r["partial_r2"],r["raw_cluster_wild_p"]))
    cols=["reference","scenario","omitted_study","marker","minimum_calls","time_basis","ref_profiles","ref_sites","ref_df","ref_resid","ref_r2","ref_raw_p"]
    ref=pd.DataFrame(refs,columns=cols)
    ref=ref.merge(grid,on=["scenario","omitted_study","marker","minimum_calls","time_basis"],validate="many_to_one")
    for a,b in [("ref_profiles","analysed_profiles"),("ref_sites","sites"),("ref_df","effect_df"),("ref_resid","residual_df")]:
        assert ref[a].eq(ref[b]).all(),(a,b)
    np.testing.assert_allclose(ref.ref_r2,ref.partial_r2,atol=1e-9,rtol=0)
    ref["raw_p_difference"]=ref.raw_p-ref.ref_raw_p
    outcols=cols+["raw_p","raw_p_difference"]
    ref[outcols].to_csv(output/"reference_parity.csv",index=False,float_format="%.12g")
    if grid.wild_draws.iloc[0]==9999:
        # Changed numerical treatment of exact ties, if any, is reported explicitly.
        assert ref.raw_p_difference.abs().max()<=.0003,ref.loc[ref.raw_p_difference.abs().idxmax(),outcols]
    return {"comparisons":len(ref),"largest_abs_r2_difference":float((ref.ref_r2-ref.partial_r2).abs().max()),
            "largest_abs_raw_p_difference":float(ref.raw_p_difference.abs().max())}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wild-draws",type=int,default=9999)
    parser.add_argument("--output",type=Path,default=HERE)
    args=parser.parse_args()
    if args.wild_draws<1: parser.error("wild-draws must be positive")
    args.output.mkdir(parents=True,exist_ok=True)
    result=compute_grid(load_catalogue(),args.wild_draws)
    parity=validate(result,args.output)
    result.to_csv(args.output/"specification_grid.csv",index=False,float_format="%.12g")
    print(json.dumps({"grid_rows":len(result),"estimable":int(result.raw_p.notna().sum()),**parity}))
