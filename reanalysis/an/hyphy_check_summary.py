"""Compare the global dN/dS of HyPhy (MG94xREV, fitted by SLAC) with the GY94 M0 estimates of the own implementation."""
import json, pathlib, numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
S = pathlib.Path(__file__).resolve().parent.parent
SP = {'del': 'L. delbrueckii', 'pla': 'L. plantarum', 'rha': 'L. rhamnosus'}
rows = []
for f in sorted((S / 'an/hyphy_check').glob('*.SLAC.json')):
    gene, tag = f.name.split('.')[:2]; g = json.load(open(f))['fits']['Global MG94xREV']
    rows.append(dict(gene=gene, species=SP[tag], omega_MG94_HyPhy=list(g['Rate Distributions'].values())[0][0][0], lnL_MG94_HyPhy=g['Log Likelihood']))
d = pd.DataFrame(rows).merge(pd.read_csv(S / 'an/m0_m2_fits.csv')[['species', 'gene', 'omega_M0']].rename(columns={'omega_M0': 'omega_M0_own_GY94'}), on=['species', 'gene'])
d.to_csv(S / 'an/hyphy_check/hyphy_vs_own.csv', index=False)
rho = spearmanr(d.omega_MG94_HyPhy, d.omega_M0_own_GY94)
print(d.round(4).to_string()); print('Spearman rho %.3f p %.2g' % (rho.correlation, rho.pvalue))
print('ratio HyPhy/own median', (d.omega_MG94_HyPhy / d.omega_M0_own_GY94).median().round(2))
P = d.pivot(index='gene', columns='species', values='omega_MG94_HyPhy'); tests = []
for a, b in [('L. delbrueckii', 'L. rhamnosus'), ('L. delbrueckii', 'L. plantarum'), ('L. plantarum', 'L. rhamnosus')]:
    tests.append(dict(comparison=f'{a} vs {b}', genes_first_higher=int((P[a] > P[b]).sum()), p=wilcoxon(P[a], P[b]).pvalue))
t = pd.DataFrame(tests); ps = t.p.values; o = np.argsort(ps); adj = np.empty(3); run = 0
for k, i in enumerate(o): run = max(run, min(1, ps[i] * (3 - k))); adj[i] = run
t['p_holm'] = adj; t.to_csv(S / 'an/hyphy_check/hyphy_species_tests.csv', index=False); print(t.round(4)); print(P.median().round(3))
