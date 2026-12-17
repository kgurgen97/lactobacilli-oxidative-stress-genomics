import pathlib
import sys, json, time, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import warnings; warnings.filterwarnings('ignore')
from codon import Model, simulate
from dnds import codon_alignment
S = str(__import__('pathlib').Path(__file__).resolve().parent.parent) + '/'
d = json.load(open(S + 'an/orth_delbrueckii.json'))
names, ca = codon_alignment(d['L. delbrueckii|recN']['cds'])
t0 = time.time(); m = Model(ca).fit(); print('real recN delbrueckii: omega %.4f kappa %.2f lnL %.2f tree %.3f (%.0fs)' % (m.omega, m.kappa, m.ll, m.t.sum(), time.time() - t0))
rng = np.random.default_rng(1)
for w in (0.02, 0.1, 0.2):
    for rep in range(2):
        sim = simulate(m, 3.0, w, 500, rng)
        ms = Model(sim); ms.t = m.t.copy(); ms.edges = m.edges; ms.children = m.children; ms.order = m.order; ms.root = m.root
        ms.fit(); print('true omega %.2f -> %.4f (kappa %.2f)' % (w, ms.omega, ms.kappa))
