import pathlib
import sys, json, numpy as np, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from codon import Model, simulate
from dnds import codon_alignment
S = str(__import__('pathlib').Path(__file__).resolve().parent.parent) + '/'
d = json.load(open(S + 'an/orth_delbrueckii.json'))
names, ca = codon_alignment(d['L. delbrueckii|recN']['cds'])
m = Model(ca).fit(); m.t = m.t * 10
rng = np.random.default_rng(7); res = []
for w, k in [(0.02, 2.0), (0.1, 3.0), (0.3, 4.0)]:
    sim = simulate(m, k, w, 1000, rng)
    ms = Model(sim); ms.edges, ms.children, ms.order, ms.root = m.edges, m.children, m.order, m.root
    ms.t = m.t * np.exp(rng.normal(0, 0.3, len(m.t)))   # perturbed start
    ms.fit(); print('true omega %.2f kappa %.1f -> omega %.4f kappa %.2f, tree length true %.2f fitted %.2f' % (w, k, ms.omega, ms.kappa, m.t.sum(), ms.t.sum()))
