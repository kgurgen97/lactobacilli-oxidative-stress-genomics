"""Uniform estimate of gene truncation (candidate pseudogenisation) in conserved genes across the 93 genomes.
Gene set: proteins that are reciprocal best phmmer hits between the three anchor genomes and whose three anchor
lengths lie within 10% of their median (conserved genes with an intact reference copy in every species).
For each genome the anchor protein of its species is searched against all Pyrodigal proteins. A gene is intact
when a hit with >=80% identity covers >=80% of the anchor and is 80-120% of its length; truncated when the best
hit has >=80% identity over >=30 aligned residues but fails these criteria; absent otherwise. A truncated gene
lying within 150 bp of a contig end is counted separately (possible assembly break) and left out of the rate."""
import pathlib, json, collections, numpy as np, pandas as pd, pyhmmer
from Bio import SeqIO
from scipy.stats import mannwhitneyu
S = pathlib.Path(__file__).resolve().parent.parent
M = pd.read_csv(S.parent/'paper1_results/paper1_publication_final/input_manifest_all93.csv')
ANCH = {'L. delbrueckii': 'GCF_000056065.1', 'L. plantarum': 'GCF_009913655.1', 'L. rhamnosus': 'GCF_900636965.1'}
EDGE = 150
alpha = pyhmmer.easel.Alphabet.amino()
def load(acc): return {r.id: str(r.seq).rstrip('*') for r in SeqIO.parse(S/f'cds/{acc}.faa', 'fasta')}
def block(d): return pyhmmer.easel.TextSequenceBlock([pyhmmer.easel.TextSequence(name=k.encode(), sequence=v) for k, v in d.items() if len(v) >= 30]).digitize(alpha)
def nm(x): return x if isinstance(x, str) else x.decode()
def best(qd, td):
    out = {}
    for hits in pyhmmer.hmmer.phmmer(block(qd), block(td), cpus=10, E=1e-10):
        inc = [h for h in hits if h.included]
        if inc: out[nm(hits.query.name)] = nm(inc[0].name)
    return out
A = {sp: load(a) for sp, a in ANCH.items()}
sps = list(ANCH); bh = {(x, y): best(A[x], A[y]) for x in sps for y in sps if x != y}
d, p, r = sps
trip = []
for qd, qp in bh[(d, p)].items():
    qr = bh[(d, r)].get(qd)
    if bh[(p, d)].get(qp) != qd or qr is None or bh[(r, d)].get(qr) != qd or bh[(p, r)].get(qp) != qr or bh[(r, p)].get(qr) != qp: continue
    L = [len(A[d][qd]), len(A[p][qp]), len(A[r][qr])]; m = np.median(L)
    if all(abs(x - m) / m <= 0.10 for x in L): trip.append({d: qd, p: qp, r: qr})
print('conserved triplets with consistent anchor length', len(trip))
rows = []
for sp, sub in M.groupby('species'):
    accs = sub.accession.tolist(); prot = {}; clen = {}
    for a in accs:
        prot.update(load(a))
        for rec in SeqIO.parse(S/f'g93/{a}.fna', 'fasta'): clen[(a, rec.id)] = len(rec.seq)
    q = {f'T{i}': A[sp][t[sp]] for i, t in enumerate(trip)}
    for hits in pyhmmer.hmmer.phmmer(block(q), block(prot), cpus=10, E=1e-5):
        qn = nm(hits.query.name); L = len(q[qn])
        per = collections.defaultdict(list)
        for h in hits:
            if not h.included: continue
            ali = h.best_domain.alignment
            alen = len(ali.target_sequence.replace('-', ''))
            ident = sum(c.isalpha() for c in ali.identity_sequence) / max(alen, 1)
            if ident >= 0.8 and alen >= 30:
                per[nm(h.name).split('|')[0]].append((h.score, nm(h.name), (ali.hmm_to - ali.hmm_from + 1) / L))
        for a in accs:
            hs = sorted(per.get(a, []), reverse=True)
            if not hs: rows.append(dict(species=sp, genome=a, gene=qn, status='absent')); continue
            intact = [x for x in hs if x[2] >= 0.8 and 0.8 <= len(prot[x[1]]) / L <= 1.2]
            if intact: rows.append(dict(species=sp, genome=a, gene=qn, status='intact')); continue
            _, n, cov = hs[0]; _, contig, co, strand = n.split('|'); s0, e0 = map(int, co.split('-'))
            edge = min(s0, e0) <= EDGE or max(s0, e0) >= clen[(a, contig)] - EDGE
            rows.append(dict(species=sp, genome=a, gene=qn, status='truncated at contig end' if edge else 'truncated',
                             protein=n, length_ratio=round(len(prot[n]) / L, 3), query_coverage=round(cov, 3)))
    print(sp, 'done')
D = pd.DataFrame(rows); D.to_csv(S/'an/bg/decay_calls.csv', index=False)
foc = set(M[M.is_focal].accession)
g = D.groupby(['species', 'genome']).status.value_counts().unstack(fill_value=0).reset_index()
for c in ['intact', 'truncated', 'truncated at contig end', 'absent']:
    if c not in g: g[c] = 0
g['truncated_pct'] = g.truncated / (g.intact + g.truncated) * 100
g['role'] = np.where(g.genome.isin(foc), 'focal', np.where(g.genome.isin(ANCH.values()), 'anchor', 'reference'))
g.to_csv(S/'an/bg/decay_per_genome.csv', index=False)
ref = g[g.role == 'reference']
summ = ref.groupby('species').agg(genomes=('genome', 'size'), median_truncated_pct=('truncated_pct', 'median'),
    q1=('truncated_pct', lambda x: x.quantile(.25)), q3=('truncated_pct', lambda x: x.quantile(.75)),
    median_truncated_genes=('truncated', 'median'), median_contig_end=('truncated at contig end', 'median'), median_absent=('absent', 'median')).reset_index()
tests = []
for x, y in [('L. delbrueckii', 'L. plantarum'), ('L. delbrueckii', 'L. rhamnosus'), ('L. plantarum', 'L. rhamnosus')]:
    tests.append(dict(comparison=f'{x} vs {y}', p_mannwhitney=mannwhitneyu(ref[ref.species == x].truncated_pct, ref[ref.species == y].truncated_pct).pvalue))
pd.set_option('display.width', 250)
print(len(trip)); print(summ.round(3).to_string()); print(pd.DataFrame(tests).to_string()); print(g[g.role == 'focal'].to_string())
summ.to_csv(S/'an/bg/decay_summary.csv', index=False); pd.DataFrame(tests).to_csv(S/'an/bg/decay_tests.csv', index=False)
json.dump(trip, open(S/'an/bg/decay_triplets.json', 'w'))
