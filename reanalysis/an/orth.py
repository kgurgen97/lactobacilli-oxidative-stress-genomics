"""Single-copy orthologue groups for the ten shared DNA-repair genes, per species."""
import sys, pathlib, json, numpy as np, pandas as pd, pyhmmer
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
S = pathlib.Path(__file__).resolve().parent.parent
M = pd.read_csv(S.parent/'paper1_results/paper1_publication_final/input_manifest_all93.csv')
GENES = ['ligA','mutS','recN','recO','recR','ruvA','ruvB','ssb','uvrA','uvrB']
FOCAL = {'L. rhamnosus':'Vahe','L. delbrueckii':'IAHAHI','L. plantarum':'ZPZ'}
al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load('BLOSUM62')
al.open_gap_score = -10; al.extend_gap_score = -0.5; al.mode = 'global'
def ident(a, b):
    aln = al.align(a, b)[0]
    m = sum(1 for x, y in zip(*aln) if x == y and x != '-'); L = min(len(a), len(b))
    return m / L
alpha = pyhmmer.easel.Alphabet.amino()
out = {}
for sp, sub in M.groupby('species'):
    accs = sub.accession.tolist()
    prot, cds = {}, {}
    for a in accs:
        prot.update({r.id: str(r.seq) for r in SeqIO.parse(S/f'cds/{a}.faa', 'fasta')})
        cds.update({r.id: str(r.seq) for r in SeqIO.parse(S/f'cds/{a}.ffn', 'fasta')})
    tgt = pyhmmer.easel.TextSequenceBlock([pyhmmer.easel.TextSequence(name=k.encode(), sequence=v) for k, v in prot.items()]).digitize(alpha)
    qs = [pyhmmer.easel.TextSequence(name=g.encode(), sequence=str(next(SeqIO.parse(S/f'an/ref/{g}.faa', 'fasta')).seq)).digitize(alpha) for g in GENES]
    for g, hits in zip(GENES, pyhmmer.hmmer.phmmer(qs, tgt, cpus=8)):
        h = [(x.name if isinstance(x.name, str) else x.name.decode(), x.score) for x in hits if x.included and x.evalue < 1e-10]
        by = {}
        for n, sc in h: by.setdefault(n.split('|')[0], []).append((n, sc))
        # anchor: a reference genome with the modal number of hits
        counts = {a: len(by.get(a, [])) for a in accs}
        mode = pd.Series(counts).mode().iloc[0]
        anchor = next(a for a in accs if a != FOCAL[sp] and counts[a] == mode)
        seeds = sorted(by[anchor], key=lambda t: -t[1])
        groups = {s[0]: {} for s in seeds}
        for a in accs:
            for n, sc in by.get(a, []):
                ids = [(ident(prot[n], prot[s[0]]), s[0]) for s in seeds]
                bi, bs = max(ids)
                if bi >= 0.80:
                    groups[bs].setdefault(a, []).append((bi, n))
        g0 = seeds[0][0]  # highest-scoring paralogue = orthologue of the B. subtilis reference
        grp = groups[g0]
        # a genome with two close copies keeps the copy closest to the anchor (Panaroo separates such copies by gene context)
        single = {a: max(v)[1] for a, v in grp.items()}
        out[f'{sp}|{g}'] = {'n_hits': len(h), 'n_paralog_groups': len(seeds), 'n_single': len(single),
                            'n_multi': sum(len(v) > 1 for v in grp.values()), 'members': single,
                            'other_groups': {s[0]: {a: [n for _, n in v] for a, v in groups[s[0]].items()} for s in seeds[1:]}}
        print(sp, g, 'hits', len(h), 'paralogue groups', len(seeds), 'single-copy genomes', len(single), 'multi', out[f'{sp}|{g}']['n_multi'])
    json.dump({k: {'cds': {a: cds[n] for a, n in v['members'].items()}} | {kk: vv for kk, vv in v.items() if kk != 'members'} | {'ids': v['members']}
               for k, v in out.items() if k.startswith(sp)}, open(S/f'an/orth_{sp.split()[1]}.json', 'w'))
