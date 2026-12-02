"""Illustrative detection rates on matched synthetic individuals under two profile thresholds."""
from __future__ import annotations

import argparse
from pathlib import Path

from run_specs import (HERE, REV, FORMS, MARKERS, build_profiles, indicators, load_catalogue,
                       model_arrays, np, pd, rng_for, time_design, wild_test)


def fit_layout(table, minimum, all_sites):
    selected = table.loc[table.n>=minimum]
    selected = selected.loc[selected.country.map(selected.country.value_counts())>1]
    effect=time_design(selected,FORMS[0])
    design=model_arrays(selected,effect)
    m0,m1,clusters,effect_df,residual_df=design
    country=indicators(selected.country,sorted(selected.country.unique()))
    q0=np.linalg.qr(country,mode="reduced")[0]
    u,s,_=np.linalg.svd(m0@effect,full_matrices=False)
    qa=u[:,:effect_df]
    assert np.max(np.abs(q0.T@qa))<1e-12
    np.testing.assert_allclose(np.eye(len(m0))-q0@q0.T-qa@qa.T,m1,atol=1e-12)
    return {"index":selected.index.to_numpy(),"site_index":np.array([all_sites.index(site) for site in selected.site]),
            "unique_site_index":np.array([all_sites.index(site) for site in sorted(selected.site.unique())]),
            "design":design,"q0":q0,"qa":qa,"sites":clusters.shape[1],"profiles":len(selected),
            "calls":int(selected.n.sum()),"leverage_adj":np.sqrt(m0.diagonal())}


def bootstrap_batch(y, layout, all_site_signs):
    # y has dimensions (outer datasets within the block, profiles, haplogroup categories).
    m0,m1,_,eff,resid=layout["design"]
    errors=m0@y
    adjusted=errors/layout["leverage_adj"][None,:,None]
    s0_obs=(errors**2).sum(axis=(1,2))
    s1_obs=((m1@y)**2).sum(axis=(1,2))
    batch,n,k=y.shape
    e=adjusted.transpose(1,0,2).reshape(n,batch*k)
    signs=all_site_signs[:,layout["site_index"]]
    def projected_ss(q):
        weighted=(signs[:,None,:]*q.T[None,:,:]).reshape(-1,n)
        projection=(weighted@e).reshape(len(signs),q.shape[1],batch,k)
        return np.einsum("drbk,drbk->db",projection,projection)
    null_ss=(adjusted**2).sum(axis=(1,2))[None,:]-projected_ss(layout["q0"])
    added_ss=projected_ss(layout["qa"])
    # Algebraically identical to comparing resampled pseudo-F to observed pseudo-F.
    ge=added_ss >= null_ss*(1-s1_obs/s0_obs)[None,:]-1e-12
    p=(1+ge.sum(axis=0))/(len(signs)+1)
    p[(s0_obs <= 1e-12)|(s1_obs <= 1e-12)]=np.nan
    return p


def synthetic_batch(table, marker, categories, label, blocks, draws, batchsize):
    odds_multipliers=(1,2,4)
    target={"mtDNA":"U","Y":"R"}[marker]
    j=categories.index(target)
    sites=sorted(table.site.unique())
    site_index=np.array([sites.index(s) for s in table.site])
    counts=np.vstack(table.counts)
    countries=sorted(table.country.unique())
    ctry=table.country.to_numpy()
    # Jeffreys smoothing across all observed calls in each country.
    pools={c:(counts[ctry==c].sum(axis=0)+0.5) for c in countries}
    pools={c:p/p.sum() for c,p in pools.items()}
    site_country=table.drop_duplicates("site").set_index("site").country
    cal=pd.read_csv(REV/"calibration_results/calibration_fixed_design_summary.csv")
    kappa=float(cal.loc[(cal.marker==marker)&(cal.minimum_calls==2),"dirichlet_multinomial_kappa_hat"].iloc[0])
    sites_by_country={c:np.array([i for i,s in enumerate(sites) if site_country[s]==c]) for c in countries}
    layouts={t:fit_layout(table,t,sites) for t in (1,2)}
    late=table.period.isin(["B4","B5","B6","B7","B8"]).to_numpy()
    hist=[]
    for block in range(blocks):
        gen=rng_for(f"power:{label}:{marker}:cohorts:{block}")
        sign_rng=rng_for(f"power:{label}:{marker}:signs:{block}")
        signs=sign_rng.choice((-1.,1.),size=(draws,len(sites)))
        # Periods sampled at a given site share its latent composition. Distinct individuals
        # receive independent uniform variates, reused across both thresholds and all ORs.
        site_p=np.empty((batchsize,len(sites),len(categories)))
        for c,idx in sites_by_country.items():
            site_p[:,idx,:]=gen.dirichlet(kappa*pools[c],size=(batchsize,len(idx)))
        uniforms=[gen.random((batchsize,int(n))) for n in table.n]
        for odds in odds_multipliers:
            probs=site_p[:,site_index,:].copy()
            probs[:,late,j]*=odds
            probs/=probs.sum(axis=2,keepdims=True)
            boundaries=probs.cumsum(axis=2)
            h=np.empty_like(probs)
            for i,u in enumerate(uniforms):
                cats=(u[:,:,None] > boundaries[:,i,None,:-1]).sum(axis=2)
                sample=np.array([(cats==k).sum(axis=1) for k in range(len(categories))]).T
                assert (sample.sum(axis=1)==table.n.iloc[i]).all()
                h[:,i,:]=np.sqrt(sample/table.n.iloc[i])
            for minimum,layout in layouts.items():
                sub=h[:,layout["index"],:]
                ps=bootstrap_batch(sub,layout,signs)
                if block==0:
                    reference=wild_test(sub[0],layout["design"],signs[:,layout["unique_site_index"]])[2]
                    np.testing.assert_allclose(ps[0],reference,atol=1e-12)
                for k,p in enumerate(ps):
                    hist.append(dict(marker=marker,target=target,OR=odds,minimum_calls=minimum,
                                     block=block,replicate=block*batchsize+k,p=p,
                                     profiles=layout["profiles"],sites=layout["sites"],calls=layout["calls"],
                                     site_kappa=kappa))
    return pd.DataFrame(hist)


def report(draws, output):
    summaries=[]; contrasts=[]
    for (marker,target,odds),grp in draws.groupby(["marker","target","OR"]):
        pair=grp.pivot(index=["block","replicate"],columns="minimum_calls",values="p").dropna()
        for alpha in (.025,.05):
            for minimum in (1,2):
                viable=grp.loc[(grp.minimum_calls==minimum)&grp.p.notna()].copy()
                viable["reject"]=(viable.p<=alpha).astype(int)
                rate=viable.reject.mean()
                means=viable.groupby("block").reject.mean()
                # Blocks share an inner sign bank; independent banks and cohorts across blocks.
                se=means.std(ddof=1)/np.sqrt(len(means))
                summaries.append(dict(marker=marker,target=target,late_odds_multiplier=odds,minimum_calls=minimum,
                     sites=viable.sites.iloc[0],profiles=viable.profiles.iloc[0],calls=viable.calls.iloc[0],
                     alpha=alpha,outer_estimable=len(viable),rejections=int(viable.reject.sum()),
                     rejection_rate=rate,block_mcse=se,mc_lower=max(0,rate-1.96*se),
                     mc_upper=min(1,rate+1.96*se),site_dirichlet_kappa=viable.site_kappa.iloc[0]))
            delta=(pair[2]<=alpha).astype(int)-(pair[1]<=alpha).astype(int)
            m=delta.groupby(level="block").mean()
            se=m.std(ddof=1)/np.sqrt(len(m)); diff=delta.mean()
            contrasts.append(dict(marker=marker,target=target,late_odds_multiplier=odds,alpha=alpha,
                    paired_estimable=len(pair),n_only_ge1=int((delta==-1).sum()),n_only_ge2=int((delta==1).sum()),
                    rejection_difference_ge2_minus_ge1=diff,paired_block_mcse=se,
                    paired_mc_lower=max(-1,diff-1.96*se),paired_mc_upper=min(1,diff+1.96*se)))
    pd.DataFrame(summaries).to_csv(output/"power_detection_rates.csv",index=False,float_format="%.10g")
    pd.DataFrame(contrasts).to_csv(output/"power_paired_contrasts.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--blocks",type=int,default=50);ap.add_argument("--block-size",type=int,default=10)
    ap.add_argument("--wild-draws",type=int,default=499);ap.add_argument("--output",type=Path,default=HERE)
    args=ap.parse_args()
    if args.blocks<2 or args.block_size<1 or args.wild_draws<99: ap.error("Require >=2 blocks, positive block size, >=99 inner draws")
    args.output.mkdir(parents=True,exist_ok=True)
    data=load_catalogue(); records=[]
    for marker,col in MARKERS.items():
        categories=data.loc[data[col]!="",col].value_counts().index.tolist()
        tab=build_profiles(data,col,categories)
        records.append(synthetic_batch(tab,marker,categories,"2026-reanalysis-v1",args.blocks,args.wild_draws,args.block_size))
        print(f"Completed {marker}",flush=True)
    out=pd.concat(records,ignore_index=True);report(out,args.output)
    print(f"{len(out)} replicate-model evaluations; {out.p.isna().sum()} non-estimable")
