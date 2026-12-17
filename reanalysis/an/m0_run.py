import sys, json, pathlib, numpy as np, pandas as pd, concurrent.futures as cf, warnings
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from codon import Model
from dnds import codon_alignment
S = pathlib.Path(__file__).resolve().parent.parent
GRID = np.exp(np.linspace(np.log(0.002), np.log(1.0), 60))
def job(args):
    warnings.filterwarnings('ignore')
    sp, gene, ca = args
    m = Model(ca).fit()
    prof = m.profile(GRID)
    return dict(species=sp, gene=gene, omega=m.omega, kappa=m.kappa, lnL=m.ll, tree_length=m.t.sum(), n_codons=len(ca[0]) // 3,
                n_patterns=len(m.w), profile=list(prof))
if __name__ == '__main__':
    jobs = []
    for sp in ['L. rhamnosus', 'L. delbrueckii', 'L. plantarum']:
        d = json.load(open(S / f'an/orth_{sp.split()[1]}.json'))
        for k, v in d.items():
            names, ca = codon_alignment(v['cds']); jobs.append((sp, k.split('|')[1], ca))
    with cf.ProcessPoolExecutor(10) as ex: res = list(ex.map(job, jobs))
    json.dump({'grid': list(GRID), 'fits': res}, open(S / 'an/m0_fits.json', 'w'))
    print(pd.DataFrame(res).drop(columns='profile').pivot(index='gene', columns='species', values='omega').round(4))
