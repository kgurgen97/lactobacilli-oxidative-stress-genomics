"""Collect RELAX results (K, LRT, p, MG94 omega of test and reference branches) into one table per folder."""
import sys, json, pathlib, numpy as np, pandas as pd
S = pathlib.Path(__file__).resolve().parent.parent
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); adj = np.empty_like(p); run = 0; m = len(p)
    for k, i in enumerate(o): run = max(run, min(1, p[i] * (m - k))); adj[i] = run
    return adj
def collect(folder, pattern):
    rows = []
    for f in sorted((S / folder).glob(pattern)):
        gene, labels = f.name.split('.')[:2]
        if f.stat().st_size == 0:                          # RELAX could not start, e.g. no nonsynonymous change on test branches
            rows.append(dict(gene=gene, branches=labels, note='not evaluable: RELAX failed (test-branch omega = 0)')); continue
        j = json.load(open(f)); t = j['test results']
        mg = j['fits']['MG94xREV with separate rates for branch sets']['Rate Distributions']
        w = {k.split('*')[1]: v[0][0] for k, v in mg.items()}
        rows.append(dict(gene=gene, branches=labels, K=t['relaxation or intensification parameter'], LRT=t['LRT'], p=t['p-value'],
                         omega_test_MG94=w.get('Test'), omega_reference_MG94=w.get('Reference'), omega_unclassified_MG94=w.get('Unclassified'),
                         lnL_alternative=j['fits']['RELAX alternative']['Log Likelihood'], lnL_null=j['fits']['RELAX null']['Log Likelihood'],
                         sequences=j['input']['number of sequences'], codons=j['input']['number of sites']))
    d = pd.DataFrame(rows)
    for b, g in d[d.p.notna()].groupby('branches'): d.loc[g.index, 'p_holm'] = holm(g.p)
    return d
if __name__ == '__main__':
    d = collect(sys.argv[1], '*.RELAX.json'); d.to_csv(S / sys.argv[2], index=False)
    pd.set_option('display.width', 250); print(d.round(4).to_string())
