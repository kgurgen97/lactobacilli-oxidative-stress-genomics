"""Joint alignments and labelled trees, as in relax_prep.py, for a random sample of 50 background core genes
(Table S33 genes, DNA-repair genes excluded; numpy seed 20261219)."""
import sys, json, pathlib, numpy as np
from Bio import SeqIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
S = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(S / 'an'))
from dnds import codon_alignment
OUT = S / 'an/relax_bg'; OUT.mkdir(exist_ok=True)
TAG = {'L. delbrueckii': 'del', 'L. plantarum': 'pla', 'L. rhamnosus': 'rha'}
STOPS = {'TAA', 'TAG', 'TGA'}
core = [g for g in json.load(open(S / 'an/bg/core_genes.json')) if not g['repair_gene']]
pick = sorted(np.random.default_rng(20261219).choice(len(core), 50, replace=False))
ffn = {}
def jc_nj(names, ca, tag):
    ii = [i for i, x in enumerate(names) if x.startswith(tag)]; M = []
    for a in range(len(ii)):
        row = []
        for b in range(a):
            ok = [(u, v) for u, v in zip(ca[ii[a]], ca[ii[b]]) if u in 'ACGT' and v in 'ACGT']
            q = sum(u != v for u, v in ok) / max(len(ok), 1); row.append(-0.75 * np.log(max(1 - 4 * q / 3, 1e-6)))
        M.append(row + [0.0])
    t = DistanceTreeConstructor().nj(DistanceMatrix([names[i] for i in ii], M))
    try: t.root_at_midpoint()
    except UnboundLocalError: pass                      # all distances zero: keep the unrooted tree
    return t
def nwk(c, lab):
    bl = max(c.branch_length or 0.0, 0.0)
    return f"{c.name}:{bl:.6f}" if c.is_terminal() else '(' + ','.join(nwk(x, lab) for x in c.clades) + f"){{{lab}}}:{bl:.6f}"
for k in pick:
    g = core[k]; cds = {}
    for sp, mem in g['members'].items():
        for a, n in mem.items():
            if a not in ffn: ffn[a] = {r.id: str(r.seq) for r in SeqIO.parse(S / f'cds/{a}.ffn', 'fasta')}
            cds[f"{TAG[sp]}_{a.replace('.', '_')}"] = ffn[a][n]
    names, ca = codon_alignment(cds)
    ca = [''.join('---' if s[j:j+3] in STOPS else s[j:j+3] for j in range(0, len(s), 3)) for s in ca]
    with open(OUT / f"{g['id']}.fasta", 'w') as f:
        for n, s in zip(names, ca): f.write(f'>{n}\n{s}\n')
    parts = ['(' + ','.join(nwk(c, 'Test' if t == 'del' else 'Reference') for c in jc_nj(names, ca, t).root.clades) + '):1.0' for t in TAG.values()]
    (OUT / f"{g['id']}.internal.nwk").write_text('(' + ','.join(parts) + ');\n')
    print(g['id'], len(names), len(ca[0]) // 3, flush=True)
