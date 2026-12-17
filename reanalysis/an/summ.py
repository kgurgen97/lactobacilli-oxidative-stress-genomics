import pathlib
import pandas as pd, numpy as np, itertools
from scipy.stats import wilcoxon
S=str(__import__('pathlib').Path(__file__).resolve().parent.parent) + '/'
r=pd.read_csv(S+'an/dnds_sensitivity.csv')
def holm(p):
    o=np.argsort(p); m=len(p); adj=np.empty(m); run=0
    for k,i in enumerate(o): run=max(run,(m-k)*p[i]); adj[i]=min(1,run)
    return adj
rows=[]
for an,g in r.groupby('analysis'):
    w=g.pivot(index='gene',columns='species',values='omega')
    pairs=[('L. delbrueckii','L. rhamnosus'),('L. delbrueckii','L. plantarum'),('L. plantarum','L. rhamnosus')]
    ps=[wilcoxon(w[a],w[b]).pvalue for a,b in pairs]; adj=holm(np.array(ps))
    for (a,b),p,q in zip(pairs,ps,adj):
        rows.append(dict(analysis=an,comparison=f'{a} vs {b}',genes_first_higher=int((w[a]>w[b]).sum()),p=p,p_holm=q))
    print(an, 'medians', w.median().round(4).to_dict(), 'dS0 fraction', (g.groupby('species').n_dS0_pairs.sum()/ (g.groupby('species').n_sequences.first()*(g.groupby('species').n_sequences.first()-1)/2*10)).round(3).to_dict())
t=pd.DataFrame(rows); print(t.round(4).to_string())
t.to_csv(S+'an/dnds_sensitivity_tests.csv',index=False)
