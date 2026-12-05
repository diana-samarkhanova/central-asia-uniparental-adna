"""Independent fixed-design checks using grouped multinomial counts and QR projections."""
import sys
import json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from analysis_extensions.review_reanalysis.current_broad import current_catalogue
rows = current_catalogue().to_dict("records")
def design(groups):
    labels, code = np.unique(groups, return_inverse=True)
    return np.eye(len(labels))[code]
def orth(X):
    u,s,_ = np.linalg.svd(X, full_matrices=False)
    return u[:,s>1e-8]
def scalar_pcols(D, X, Y, cluster, rng):
    q0,q1=orth(X),orth(Y)
    n = len(q0)
    s0 = (D*D).sum(0) - ((q0.T@D)**2).sum(0)
    s1 = (D*D).sum(0) - ((q1.T@D)**2).sum(0)
    # F is monotone in SSE0 / SSE1 for these fixed ranks.
    obs = s0/s1
    e = (D-q0@(q0.T@D)) / np.sqrt(1-(q0*q0).sum(1))[:,None]
    idx=np.unique(cluster,return_inverse=True)[1]
    signs=rng.choice([-1.,1.],(999,idx.max()+1))[:,idx]
    def reduced_sse(q):
        proj = (signs[:,None,:]*q.T[None,:,:]).reshape(-1,n) @ e
        return (e*e).sum(0) - (proj.reshape(999,q.shape[1],-1)**2).sum(1)
    ratio = reduced_sse(q0) / reduced_sse(q1)
    return ((ratio >= (obs-1e-12)).sum(0)+1)/1000
def run(marker,col,seed):
    rng=np.random.default_rng(seed)
    grp=defaultdict(Counter)
    for r in rows:
        if r[col]:
            grp[r["country"],r["site_key"],r["analysis_bin"]][r[col]]+=1
    keys=sorted(grp)
    country,site,period=map(np.array,zip(*keys))
    cats=sorted({k for c in grp.values() for k in c})
    C=np.array([[grp[g][k] for k in cats] for g in keys])
    ns=C.sum(1); k=len(cats); groups=np.array([c+"|"+p for c,_,p in keys])
    cells={label:np.where(groups==label)[0] for label in sorted(set(groups))}
    pc=np.array([(C[country==ct].sum(0)+.5)/(C[country==ct].sum()+.5*k) for ct in country])
    pb=np.array([(C[cells[g]].sum(0)+10*p)/(C[cells[g]].sum()+10) for g,p in zip(groups,pc)])
    q=orth(np.column_stack((design(country),design(period))))
    # Distance test eligibility follows the published >=2 site-period profiles per cell.
    keep=np.array([len(cells[g])>=2 for g in groups])
    x0=design(country[keep]); x1=np.column_stack((x0,design(period[keep])))
    def diag(sqrtp):
        v=sqrtp.copy()
        for ids in cells.values():
            if len(ids)>=2: v[:,ids,:]=(sqrtp[:,ids,:]-sqrtp[:,ids,:].mean(1,keepdims=True))*np.sqrt(len(ids)/(len(ids)-1))
        D=np.linalg.norm(v[:,keep,:],axis=-1).T
        R=sqrtp-q@(q.T@sqrtp)
        norms=np.linalg.norm(R,axis=-1)
        xc=np.log1p(ns)-np.log1p(ns).mean()
        nc=norms-norms.mean(1,keepdims=True)
        cor=(nc@xc)/np.sqrt((nc*nc).sum(1)*(xc@xc))
        return D,cor
    D,cor=diag(np.sqrt(C/ns[:,None])[None,:,:])
    r0={"observed_Pearson":float(cor[0]),"observed_profiles_disp":int(keep.sum())}
    for name,prob in [("country_null",pc),("mean_shift",pb)]:
        cors=[]; pv=[]
        for block in range(20):
            counts=np.stack([rng.multinomial(ni,pi,size=100) for ni,pi in zip(ns,prob)],axis=1)
            D,cor=diag(np.sqrt(counts/ns[:,None]))
            cors.extend(cor);pv.extend(scalar_pcols(D,x0,x1,site[keep],rng))
        r0[name]={"mean_pearson":float(np.mean(cors)),"pearson_q025_975":np.quantile(cors,[.025,.975]).tolist(),"reject_at_05":float(np.mean(np.array(pv)<=.05))}
    return r0
out={m:run(m,c,seed) for m,c,seed in [("mtDNA","mt_category",202612021),("Y","y_category",202612022)]}
out["design"]="2000 outer samples per marker and scenario, 999 Rademacher draws per test; common signs within a block of 100 outer samples, independently redrawn across 20 blocks. Independent seeds; conditional on observed country x site x period call counts."
print(json.dumps(out, indent=2))
