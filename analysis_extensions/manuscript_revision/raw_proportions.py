import sys
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/"analysis"))
from statistical_utils import cluster_wild_p
sys.path.insert(0,str(root))
from analysis_extensions.review_reanalysis.current_broad import current_catalogue
rows=current_catalogue().to_dict("records")
for seed, col in enumerate(["mt_category","y_category"], 20261202):
    g=defaultdict(Counter)
    for row in rows:
        if row[col]:
            g[row["country"],row["site_key"],row["analysis_bin"]][row[col]]+=1
    keys=sorted(g)
    countries,sites,periods=map(np.array,zip(*keys))
    categories=sorted({k for x in g.values() for k in x})
    counts=np.array([[g[a][k] for k in categories] for a in keys]); n=counts.sum(1)
    def indicator(x):
        y,idx=np.unique(x,return_inverse=True)
        return np.eye(len(y))[idx]
    x0=indicator(countries)
    x1=np.column_stack((x0,indicator(periods)))
    a=np.linalg.matrix_rank(x0); b=np.linalg.matrix_rank(x1)
    m0=np.eye(len(keys))-x0@np.linalg.pinv(x0); m1=np.eye(len(keys))-x1@np.linalg.pinv(x1)
    # Same balanced draws for the two response codings.
    cl=np.unique(sites,return_inverse=True)[1]
    for key,response in [('proportions',counts/n[:,None]),('Hellinger',np.sqrt(counts/n[:,None]))]:
        p=cluster_wild_p(response,m0,m1,cl,b-a,len(keys)-b,9999,np.random.default_rng(seed))
        print(col,key,p)
    for k in ['B7','B8']:
        mask=(np.char.startswith(periods,k)) & (n>=2)
        print(k,int(mask.sum()),int(n[mask].sum()))
