"""Single-copy core genes shared by the three species (background set for dN/dS).
Anchors: one complete reference genome per species. Triplets are reciprocal best phmmer hits
between the three anchors (all three pairs reciprocal). Within each species a triplet member is kept
when every one of the 31 genomes has exactly one protein with >=80% identity over >=80% of the anchor
length, and that protein is 80-120% of the anchor length."""
import pathlib, json, collections, numpy as np, pandas as pd, pyhmmer
from Bio import SeqIO
S = pathlib.Path(__file__).resolve().parent.parent
M = pd.read_csv(S.parent/'paper1_results/paper1_publication_final/input_manifest_all93.csv')
ANCH = {'L. delbrueckii': 'GCF_000056065.1', 'L. plantarum': 'GCF_009913655.1', 'L. rhamnosus': 'GCF_900636965.1'}
alpha = pyhmmer.easel.Alphabet.amino()
def load(acc, kind='faa'):
    return {r.id: str(r.seq).rstrip('*') for r in SeqIO.parse(S/f'cds/{acc}.{kind}', 'fasta')}
def block(d):
    return pyhmmer.easel.TextSequenceBlock([pyhmmer.easel.TextSequence(name=k.encode(), sequence=v) for k, v in d.items() if len(v) >= 50]).digitize(alpha)
def nm(x): return x if isinstance(x, str) else x.decode()
def best(qd, td):
    """best hit per query (name, bitscore)"""
    out = {}
    for hits in pyhmmer.hmmer.phmmer(block(qd), block(td), cpus=10, E=1e-10):
        q = nm(hits.query.name)
        inc = [h for h in hits if h.included]
        if inc: out[q] = nm(inc[0].name)
    return out
A = {sp: load(a) for sp, a in ANCH.items()}
sps = list(ANCH)
bh = {}
for x in sps:
    for y in sps:
        if x != y: bh[(x, y)] = best(A[x], A[y]); print('best hits', x, y, len(bh[(x, y)]))
d, p, r = sps
trip = []
for qd, qp in bh[(d, p)].items():
    if bh[(p, d)].get(qp) != qd: continue
    qr = bh[(d, r)].get(qd)
    if qr is None or bh[(r, d)].get(qr) != qd: continue
    if bh[(p, r)].get(qp) != qr or bh[(r, p)].get(qr) != qp: continue
    trip.append({d: qd, p: qp, r: qr})
print('RBH triplets', len(trip))
keep = {i: {} for i in range(len(trip))}
for sp, sub in M.groupby('species'):
    accs = sub.accession.tolist()
    prot = {}
    for a in accs: prot.update(load(a))
    q = {f'T{i}': A[sp][t[sp]] for i, t in enumerate(trip)}
    tgt = block(prot)
    for hits in pyhmmer.hmmer.phmmer(block(q), tgt, cpus=10, E=1e-10):
        i = int(nm(hits.query.name)[1:]); L = len(q[f'T{i}'])
        per = collections.defaultdict(list)
        for h in hits:
            if not h.included: continue
            ali = h.best_domain.alignment
            ident = sum(c.isalpha() for c in ali.identity_sequence) / L
            cov = (ali.hmm_to - ali.hmm_from + 1) / L
            n = nm(h.name)
            if ident >= 0.8 and cov >= 0.8:
                per[n.split('|')[0]].append(n)
        ok = all(len(per.get(a, [])) == 1 for a in accs)
        if ok:
            mem = {a: per[a][0] for a in accs}
            if all(0.8 <= len(prot[n]) / L <= 1.2 for n in mem.values()):
                keep[i][sp] = mem
    print(sp, 'single-copy core of triplets', sum(sp in v for v in keep.values()))
core = {i: v for i, v in keep.items() if len(v) == 3}
print('triplets single-copy in all 93 genomes', len(core))
# flag the ten DNA-repair genes so they can be excluded from the background
rep = {}
for sp in sps:
    o = json.load(open(S/f'an/orth_{sp.split()[1]}.json'))
    for k, v in o.items(): rep[v['ids'].get(ANCH[sp])] = k.split('|')[1]
res = []
for i, v in core.items():
    g = {rep.get(v[sp][ANCH[sp]]) for sp in sps} - {None}
    res.append({'id': f'core{i:04d}', 'repair_gene': ';'.join(sorted(g)), 'anchors': {sp: trip[i][sp] for sp in sps}, 'members': v})
print('repair genes among core', [x['repair_gene'] for x in res if x['repair_gene']])
json.dump(res, open(S/'an/bg/core_genes.json', 'w'))
