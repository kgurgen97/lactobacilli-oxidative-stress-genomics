"""Tables S30A and S30B from the codon-model fits (an/m0_m2_fits.csv)."""
import pathlib, numpy as np, pandas as pd
from scipy.stats import wilcoxon, chi2
S = pathlib.Path(__file__).resolve().parent.parent; X = S / 'extra'; X.mkdir(exist_ok=True)
f = pd.read_csv(S / 'an/m0_m2_fits.csv')
f['p_LRT_2ratio'] = chi2.sf(f.LRT_2ratio.clip(lower=0), 1)
cols = ['species', 'gene', 'omega_M0', 'lnL_M0', 'omega_internal', 'omega_terminal', 'kappa2', 'lnL2', 'LRT_2ratio',
        'internal_length', 'terminal_length', 'omega_M0_without_focal', 'p_LRT_2ratio']
f[cols].round(4).to_csv(X / 'S30A.csv', index=False)
rows = []
for est, col in [('M0 (one ratio)', 'omega_M0'), ('two-ratio model, internal branches', 'omega_internal'), ('M0, focal genome excluded', 'omega_M0_without_focal')]:
    P = f.pivot(index='gene', columns='species', values=col); block = []
    for a, b in [('L. delbrueckii', 'L. rhamnosus'), ('L. delbrueckii', 'L. plantarum'), ('L. plantarum', 'L. rhamnosus')]:
        block.append(dict(estimate=est, comparison=f'{a} vs {b}', genes_first_higher=int((P[a] > P[b]).sum()), p=wilcoxon(P[a], P[b]).pvalue))
    ps = np.array([r['p'] for r in block]); o = np.argsort(ps); adj = np.empty(3); run = 0
    for k, i in enumerate(o): run = max(run, min(1, ps[i] * (3 - k))); adj[i] = run
    for r, q in zip(block, adj): r['p'] = round(r['p'], 4); r['p_holm'] = round(q, 4); rows.append(r)
pd.DataFrame(rows).to_csv(X / 'S30B.csv', index=False); print(pd.DataFrame(rows).to_string())
