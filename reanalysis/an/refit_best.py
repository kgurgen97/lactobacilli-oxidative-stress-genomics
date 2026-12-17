"""Refit Lab. delbrueckii uvrA, the one alignment whose published codon-model fit was a local optimum. The best of the
three starts in sim_real.py (start 2) is reproduced with the same random seed; random restarts are added and the fit
with the highest likelihood is kept."""
import sys, json, pathlib, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
S = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(S / 'an'))
from codon import Model, fit2
from dnds import codon_alignment
d = json.load(open(S / 'an/orth_delbrueckii.json'))
names, ca = codon_alignment(d['L. delbrueckii|uvrA']['cds'])
SP = ['L. delbrueckii', 'L. plantarum', 'L. rhamnosus']; seed = 20261217
for sp in SP:
    for k in json.load(open(S / f'an/orth_{sp.split()[1]}.json')):
        seed += 1
        if k == 'L. delbrueckii|uvrA': SEED = seed
def start2(aln):
    r0 = np.random.default_rng(SEED); m = Model(aln); m.t = m.t * np.exp(r0.normal(0, 0.5, len(m.t))); return m.fit(kappa=1.0, omega=0.01)
rng = np.random.default_rng(3)
def best_fit(aln):
    out = start2(aln)
    for k0, w0, sd in [(2.0, 0.1, 0), (1.0, 0.01, 0.5), (5.0, 0.5, 0.5), (1.0, 0.01, 0.5), (3.0, 0.2, 0.5)]:
        m = Model(aln); m.t = m.t * np.exp(rng.normal(0, sd, len(m.t))) if sd else m.t; m.fit(kappa=k0, omega=w0)
        if out is None or m.ll > out.ll: out = m
    return out
m = best_fit(ca); r = dict(species='L. delbrueckii', gene='uvrA', omega_M0=m.omega, lnL_M0=m.ll); r.update(fit2(m))
r['LRT_2ratio'] = 2 * (r['lnL2'] - r['lnL_M0'])
mf = best_fit([ca[i] for i, n in enumerate(names) if n != 'IAHAHI']); r['omega_M0_without_focal'] = mf.omega
print(r)
f = pd.read_csv(S / 'an/m0_m2_fits.csv'); i = f.index[(f.species == 'L. delbrueckii') & (f.gene == 'uvrA')][0]
for k, v in r.items(): f.loc[i, k] = v
f.to_csv(S / 'an/m0_m2_fits.csv', index=False)
