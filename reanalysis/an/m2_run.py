import sys, json, pathlib, numpy as np, pandas as pd, concurrent.futures as cf, warnings
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from codon import Model, fit2
from dnds import codon_alignment
S = pathlib.Path(__file__).resolve().parent.parent
FOCAL = {'L. rhamnosus': 'Vahe', 'L. delbrueckii': 'IAHAHI', 'L. plantarum': 'ZPZ'}
def job(a):
    warnings.filterwarnings('ignore'); sp, gene, names, ca = a
    m = Model(ca).fit(); r = dict(species=sp, gene=gene, omega_M0=m.omega, lnL_M0=m.ll)
    r.update(fit2(m)); r['LRT_2ratio'] = 2 * (r['lnL2'] - r['lnL_M0'])
    keep = [i for i, n in enumerate(names) if n != FOCAL[sp]]
    mf = Model([ca[i] for i in keep]).fit(); r['omega_M0_without_focal'] = mf.omega
    return r
if __name__ == '__main__':
    jobs = []
    for sp in FOCAL:
        d = json.load(open(S / f'an/orth_{sp.split()[1]}.json'))
        for k, v in d.items():
            names, ca = codon_alignment(v['cds']); jobs.append((sp, k.split('|')[1], names, ca))
    with cf.ProcessPoolExecutor(10) as ex: res = pd.DataFrame(list(ex.map(job, jobs)))
    res.to_csv(S / 'an/m0_m2_fits.csv', index=False)
    for c in ['omega_M0', 'omega_internal', 'omega_terminal', 'omega_M0_without_focal']:
        print(c); print(res.pivot(index='gene', columns='species', values=c).round(4).to_string())
    print(res.groupby('species')[['internal_length', 'terminal_length']].median())
