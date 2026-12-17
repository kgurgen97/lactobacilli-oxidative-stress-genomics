"""Write Supplementary Tables S33 (background dN/dS) and S34 (PHI recombination test)."""
import json, pathlib, numpy as np, pandas as pd
from scipy.stats import wilcoxon
S = pathlib.Path(__file__).resolve().parent.parent; X = S/'extra'; X.mkdir(exist_ok=True)
core = json.load(open(S/'an/bg/core_genes.json')); rep = {g['id']: g['repair_gene'] for g in core}
anc = {g['id']: g['anchors'] for g in core}
bg = pd.read_csv(S/'an/bg/bg_dnds.csv')
bg['set'] = bg.core_id.map(lambda x: 'DNA repair (' + rep[x] + ')' if rep[x] else 'background')
bg['anchor_protein'] = [anc[c][s] for c, s in zip(bg.core_id, bg.species)]
bg['used_in_comparison'] = (bg.n_valid_pairs >= 30) & (bg.set == 'background')
a = bg[['core_id', 'set', 'species', 'anchor_protein', 'aln_codons', 'n_valid_pairs', 'n_dS0_pairs', 'mean_dN', 'mean_dS', 'omega', 'used_in_comparison']].round(5)
a.to_csv(X/'S33A.csv', index=False)
pd.read_csv(S/'an/bg/bg_within.csv').round(4).to_csv(X/'S33B.csv', index=False)
b = pd.read_csv(S/'an/bg/bg_between.csv')
b['background_wilcoxon_p'] = b.background_wilcoxon_p.map(lambda p: f'{p:.1e}')
b.round(4).to_csv(X/'S33C.csv', index=False)
ph = pd.read_csv(S/'an/bg/phi_all.csv')
ph['recombination_signal'] = np.where(ph.p.isna(), 'not testable (<4 informative sites)', np.where(ph.p < 0.05, 'p < 0.05', 'no'))
r = ph[ph.set == 'DNA repair'][['species', 'gene', 'length', 'n_informative', 'k', 'phi', 'phi_perm_mean', 'p', 'recombination_signal']].round(4)
r.to_csv(X/'S34A.csv', index=False)
bgp = ph[ph.set == 'background'][['species', 'gene', 'length', 'n_informative', 'k', 'phi', 'phi_perm_mean', 'p', 'recombination_signal']].rename(columns={'gene': 'core_id'}).round(4)
bgp.to_csv(X/'S34B.csv', index=False)
rows = []
for (s_, sp), g in ph.groupby(['set', 'species']):
    v = g.p.dropna()
    rows.append(dict(gene_set=s_, species=sp, genes=len(g), testable=len(v), p_below_0_05=int((v < 0.05).sum()),
                     percent_of_testable=round((v < 0.05).mean() * 100, 1), median_length_bp=g.length.median()))
summ = pd.DataFrame(rows)
# omega comparison restricted to genes without recombination signal
B = bg[bg.used_in_comparison].pivot(index='core_id', columns='species', values='omega')
P = ph[ph.set == 'background'].pivot(index='gene', columns='species', values='p')
R = pd.read_csv(S/'an/dnds_sensitivity.csv').query("analysis == 'primary'").pivot(index='gene', columns='species', values='omega')
PR = ph[ph.set == 'DNA repair'].pivot(index='gene', columns='species', values='p')
rows = []
for x, y in [('L. delbrueckii', 'L. plantarum'), ('L. delbrueckii', 'L. rhamnosus'), ('L. plantarum', 'L. rhamnosus')]:
    ok = (P[x] >= 0.05) & (P[y] >= 0.05); bb = B.loc[B.index.intersection(ok[ok].index), [x, y]].dropna()
    okr = (PR[x].fillna(1) >= 0.05) & (PR[y].fillna(1) >= 0.05); rr = R.loc[okr[okr].index, [x, y]]
    rows.append(dict(comparison=f'{x} vs {y}', background_genes=len(bb), background_first_higher_pct=round((bb[x] > bb[y]).mean() * 100, 1),
                     background_median_first=round(bb[x].median(), 4), background_median_second=round(bb[y].median(), 4),
                     background_wilcoxon_p=f'{wilcoxon(bb[x], bb[y]).pvalue:.1e}',
                     repair_genes=', '.join(rr.index), repair_first_higher=f'{int((rr[x] > rr[y]).sum())}/{len(rr)}'))
summ.to_csv(X/'S34C.csv', index=False); pd.DataFrame(rows).to_csv(X/'S34D.csv', index=False)
print(summ.to_string()); print(pd.DataFrame(rows).to_string())
