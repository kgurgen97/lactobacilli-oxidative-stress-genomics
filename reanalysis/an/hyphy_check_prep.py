"""Per-species codon alignments and neighbour-joining trees for an independent fit of the global dN/dS in HyPhy.
The alignments are the species subsets of the joint alignments in an/relax (columns that are gaps in every sequence of
the species removed); the trees are Jukes-Cantor neighbour-joining trees, as in the codon models of Table S30."""
import pathlib, numpy as np
from Bio import SeqIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
S = pathlib.Path(__file__).resolve().parent.parent; R = S / 'an/relax'; OUT = S / 'an/hyphy_check'; OUT.mkdir(exist_ok=True)
def nwk(c):
    bl = max(c.branch_length or 0.0, 0.0)
    return f"{c.name}:{bl:.6f}" if c.is_terminal() else '(' + ','.join(nwk(x) for x in c.clades) + f"):{bl:.6f}"
for f in sorted(R.glob('*.fasta')):
    g = f.stem; recs = list(SeqIO.parse(f, 'fasta'))
    for tag in ['del', 'pla', 'rha']:
        sub = [(r.id, str(r.seq)) for r in recs if r.id.startswith(tag)]
        L = len(sub[0][1]) // 3
        keep = [k for k in range(L) if any(s[3*k:3*k+3] != '---' for _, s in sub)]
        sub = [(n, ''.join(s[3*k:3*k+3] for k in keep)) for n, s in sub]
        with open(OUT / f'{g}.{tag}.fasta', 'w') as fh:
            for n, s in sub: fh.write(f'>{n}\n{s}\n')
        M = []
        for i in range(len(sub)):
            row = []
            for j in range(i):
                ok = [(u, v) for u, v in zip(sub[i][1], sub[j][1]) if u in 'ACGT' and v in 'ACGT']
                q = sum(u != v for u, v in ok) / max(len(ok), 1); row.append(-0.75 * np.log(max(1 - 4 * q / 3, 1e-6)))
            M.append(row + [0.0])
        t = DistanceTreeConstructor().nj(DistanceMatrix([n for n, _ in sub], M))
        (OUT / f'{g}.{tag}.nwk').write_text('(' + ','.join(nwk(c) for c in t.root.clades) + ');\n')
print('written', len(list(OUT.glob('*.fasta'))))
