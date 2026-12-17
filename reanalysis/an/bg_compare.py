"""Compare DNA-repair omega (genes with omega = 0 in either species are left out of the log ratios, for repair and background genes alike) with the background core-genome omega, within and between species."""
import json, pathlib, numpy as np, pandas as pd
from scipy.stats import wilcoxon, mannwhitneyu
S = pathlib.Path(__file__).resolve().parent.parent
SP = ['L. delbrueckii', 'L. plantarum', 'L. rhamnosus']
MINPAIRS = 30
core = {g['id']: g['repair_gene'] for g in json.load(open(S/'an/bg/core_genes.json'))}
bg = pd.read_csv(S/'an/bg/bg_dnds.csv')
bg = bg[bg.core_id.map(core) == ''].copy() if bg.core_id.map(core).eq('').any() else bg[bg.core_id.map(lambda x: not core[x])]
bg.loc[bg.n_valid_pairs < MINPAIRS, 'omega'] = np.nan
rp = pd.read_csv(S/'an/dnds_sensitivity.csv'); rp = rp[rp.analysis == 'primary']
R = rp.pivot(index='gene', columns='species', values='omega')
B = bg.pivot(index='core_id', columns='species', values='omega')
rows = []
for sp in SP:
    b = B[sp].dropna(); r = R[sp]
    pct = [(b < x).mean() * 100 for x in r]
    mw = mannwhitneyu(r, b, alternative='two-sided')
    rows.append(dict(species=sp, n_background=len(b), background_median=b.median(), background_q1=b.quantile(.25), background_q3=b.quantile(.75),
                     background_mean_dS=bg[(bg.species == sp) & bg.omega.notna()].mean_dS.median(),
                     repair_median=r.median(), repair_genes_above_bg_median=int((r > b.median()).sum()),
                     repair_median_percentile=np.median(pct), mannwhitney_p=mw.pvalue))
within = pd.DataFrame(rows)
rng = np.random.default_rng(20261217)
rows = []
for a, c in [('L. delbrueckii', 'L. plantarum'), ('L. delbrueckii', 'L. rhamnosus'), ('L. plantarum', 'L. rhamnosus')]:
    bb = B[[a, c]].dropna(); pos = bb[(bb[a] > 0) & (bb[c] > 0)]; lb = np.log(pos[a] / pos[c])
    w = wilcoxon(bb[a], bb[c])
    rpos = R[[a, c]].dropna(); rpos = rpos[(rpos[a] > 0) & (rpos[c] > 0)]; lr = np.log(rpos[a] / rpos[c])
    mw = mannwhitneyu(lr, lb, alternative='two-sided')
    null = np.array([np.median(rng.choice(lb.values, len(lr), replace=False)) for _ in range(10000)])
    p_res = (np.sum(np.abs(null - np.median(lb)) >= abs(np.median(lr) - np.median(lb))) + 1) / (len(null) + 1)
    rows.append(dict(comparison=f'{a} vs {c}', n_background=len(bb), n_background_log_ratio=len(lb), background_first_higher_pct=(bb[a] > bb[c]).mean() * 100,
                     background_median_ratio=np.exp(lb.median()), background_wilcoxon_p=w.pvalue,
                     repair_first_higher=f'{int((R[a] > R[c]).sum())}/{len(R)}', n_repair_log_ratio=len(lr), repair_median_ratio=np.exp(lr.median()),
                     repair_vs_background_ratio_mannwhitney_p=mw.pvalue, repair_vs_background_ratio_resampling_p=p_res))
between = pd.DataFrame(rows)
pd.set_option('display.width', 250)
print(within.round(4).to_string()); print(between.round(4).to_string())
within.to_csv(S/'an/bg/bg_within.csv', index=False); between.to_csv(S/'an/bg/bg_between.csv', index=False)
