"""Reproduce the NG86 pairwise dN/dS estimator and run the sensitivity analyses."""
import json, zlib, pathlib, numpy as np, pandas as pd, pyfamsa, concurrent.futures as cf
from Bio.Seq import Seq
from Bio.codonalign.codonseq import CodonSeq, cal_dn_ds
S = pathlib.Path(__file__).resolve().parent.parent
SEED, NB = 20260723, 2000
FOCAL = {'L. rhamnosus': 'Vahe', 'L. delbrueckii': 'IAHAHI', 'L. plantarum': 'ZPZ'}

def codon_alignment(cds):
    names = list(cds); seqs = [cds[n][:len(cds[n]) // 3 * 3] for n in names]
    seqs = [x[:-3] if x[-3:] in ('TAA', 'TAG', 'TGA') else x for x in seqs]
    prots = [str(Seq(s).translate()) for s in seqs]
    aln = pyfamsa.Aligner(guide_tree='upgma').align([pyfamsa.Sequence(n.encode(), p.encode()) for n, p in zip(names, prots)])
    al = {x.id.decode(): x.sequence.decode() for x in aln}
    out = []
    for n, s in zip(names, seqs):
        i = 0; cod = []
        for aa in al[n]:
            if aa == '-': cod.append('---')
            else: cod.append(s[i:i + 3]); i += 3
        out.append(''.join(cod))
    return names, out

def pairwise(ca):
    n = len(ca); dn = np.full((n, n), np.nan); ds = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(i + 1, n):
            try:
                a, b = cal_dn_ds(CodonSeq(ca[i]), CodonSeq(ca[j]), method='NG86')
                dn[i, j] = dn[j, i] = float(a); ds[i, j] = ds[j, i] = float(b)
            except Exception:
                pass
    return dn, ds

def omega(dn, ds, idx=None, allow_ds0=False):
    if idx is not None: dn = dn[np.ix_(idx, idx)]; ds = ds[np.ix_(idx, idx)]
    u = np.triu_indices(dn.shape[0], 1); a, b = dn[u], ds[u]
    v = np.isfinite(a) & np.isfinite(b) & (a >= 0) & (b < 3) & ((b >= 0) if allow_ds0 else (b > 0))
    return (a[v].mean() / b[v].mean() if v.any() and b[v].mean() > 0 else np.nan), int(v.sum()), int(((b == 0) & np.isfinite(b)).sum())

def boot(dn, ds, seed, idx=None, allow_ds0=False):
    rng = np.random.default_rng(seed)
    base = np.arange(dn.shape[0]) if idx is None else np.asarray(idx)
    vals = []
    for _ in range(NB):
        smp = base[rng.integers(0, len(base), size=len(base))]
        w = omega(dn, ds, smp, allow_ds0)[0]
        if np.isfinite(w): vals.append(w)
    return np.percentile(vals, [50, 2.5, 97.5])

def run(key):
    sp, gene, names, ca = key
    dn, ds = pairwise(ca)
    np.savez(S / f'an/pw/{sp.split()[1]}_{gene}.npz', dn=dn, ds=ds, names=np.array(names))
    seed = SEED + zlib.crc32(f'{sp}|{gene}'.encode())
    nf = [i for i, n in enumerate(names) if n != FOCAL[sp]]
    rows = []
    for label, idx, z in [('primary', None, False), ('including_dS0', None, True), ('without_focal', nf, False)]:
        w, nv, n0 = omega(dn, ds, idx, z)
        md, lo, hi = boot(dn, ds, seed, idx, z)
        rows.append(dict(species=sp, gene=gene, analysis=label, n_sequences=len(names) if idx is None else len(idx),
                         omega=w, boot_median=md, ci_lo=lo, ci_hi=hi, n_valid_pairs=nv, n_dS0_pairs=n0))
    return rows

if __name__ == '__main__':
    (S / 'an/pw').mkdir(exist_ok=True)
    jobs = []
    for sp in FOCAL:
        d = json.load(open(S / f'an/orth_{sp.split()[1]}.json'))
        for k, v in d.items():
            names, ca = codon_alignment(v['cds'])
            jobs.append((sp, k.split('|')[1], names, ca))
    rows = []
    with cf.ProcessPoolExecutor(10) as ex:
        for r in ex.map(run, jobs): rows += r
    pd.DataFrame(rows).to_csv(S / 'an/dnds_sensitivity.csv', index=False)
