"""Pairwise NG86 omega (primary mask 0<dS<3) for the background single-copy core genes;
codon alignments are saved for the recombination test."""
import sys, json, pathlib, numpy as np, pandas as pd, concurrent.futures as cf
from Bio import SeqIO
S = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(S/'an'))
from dnds import codon_alignment, pairwise, omega
def run(job):
    gid, sp, cds = job
    names, ca = codon_alignment(cds)
    dn, ds = pairwise(ca)
    w, nv, n0 = omega(dn, ds)
    u = np.triu_indices(len(names), 1); b = ds[u]; a = dn[u]
    v = np.isfinite(a) & np.isfinite(b) & (b > 0) & (b < 3)
    return dict(core_id=gid, species=sp, omega=w, mean_dN=a[v].mean() if v.any() else np.nan,
                mean_dS=b[v].mean() if v.any() else np.nan, n_valid_pairs=nv, n_dS0_pairs=n0,
                aln_codons=len(ca[0]) // 3), (gid, sp, names, ca)
if __name__ == '__main__':
    core = json.load(open(S/'an/bg/core_genes.json'))
    ffn = {}
    jobs = []
    for g in core:
        for sp, mem in g['members'].items():
            cds = {}
            for a, n in mem.items():
                if a not in ffn: ffn[a] = {r.id: str(r.seq) for r in SeqIO.parse(S/f'cds/{a}.ffn', 'fasta')}
                cds[a] = ffn[a][n]
            jobs.append((g['id'], sp, cds))
    if len(sys.argv) > 1: jobs = jobs[:int(sys.argv[1])]
    rows, alns = [], {}
    with cf.ProcessPoolExecutor(10) as ex:
        for k, (r, al) in enumerate(ex.map(run, jobs, chunksize=2)):
            rows.append(r); alns[f'{al[0]}|{al[1]}'] = {'names': al[2], 'aln': al[3]}
            if k % 100 == 0: print(k, flush=True)
    pd.DataFrame(rows).to_csv(S/'an/bg/bg_dnds.csv', index=False)
    json.dump(alns, open(S/'an/bg/core_alignments.json', 'w'))
