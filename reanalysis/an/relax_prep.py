"""Joint codon alignments and trees of the three species for HyPhy (RELAX, FitMG94).

For each of the ten shared DNA-repair genes the coding sequences of all 93 genomes (orthologue groups in
an/orth_*.json) are aligned together at the protein level with FAMSA and back-translated. Internal stop codons are
masked as gaps. Within each species a neighbour-joining tree is built from Jukes-Cantor nucleotide distances and rooted at
the midpoint, and the three subtrees are joined at a star root. Internal branches inside the Lab. delbrueckii clade are labelled {Test}, internal branches inside the Lpb. plantarum and
Lcb. rhamnosus clades {Reference}; terminal branches and the branches between species stay unlabelled. A second tree
labels every branch inside each species clade, terminal ones included. Between-species NG86 dS is recorded to judge
saturation."""
import sys, json, pathlib, itertools, numpy as np, pandas as pd
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from Bio.codonalign.codonseq import CodonSeq, cal_dn_ds
S = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(S / 'an'))
from dnds import codon_alignment
OUT = S / 'an/relax'; OUT.mkdir(exist_ok=True)
SP = {'L. delbrueckii': 'del', 'L. plantarum': 'pla', 'L. rhamnosus': 'rha'}
STOPS = {'TAA', 'TAG', 'TGA'}
rng = np.random.default_rng(20261219)
genes = sorted({k.split('|')[1] for sp in SP for k in json.load(open(S / f'an/orth_{sp.split()[1]}.json'))})
rows, sat = [], []
for g in genes:
    cds = {}
    for sp, tag in SP.items():
        d = json.load(open(S / f'an/orth_{sp.split()[1]}.json'))
        for acc, s in d[f'{sp}|{g}']['cds'].items(): cds[f"{tag}_{acc.replace('.', '_')}"] = s
    names, ca = codon_alignment(cds)
    masked = 0
    for i, s in enumerate(ca):
        cods = [s[j:j + 3] for j in range(0, len(s), 3)]
        masked += sum(c in STOPS for c in cods)
        ca[i] = ''.join('---' if c in STOPS else c for c in cods)
    with open(OUT / f'{g}.fasta', 'w') as f:
        for n, s in zip(names, ca): f.write(f'>{n}\n{s}\n')
    # tree: one neighbour-joining subtree per species from Jukes-Cantor nucleotide distances, joined at a star root;
    # synonymous sites are saturated between these genera, so branches between species are left unlabelled
    def nj_species(tag):
        ii = [i for i, x in enumerate(names) if x.startswith(tag)]; M = []
        for a_ in range(len(ii)):
            row = []
            for b_ in range(a_):
                x, y = ca[ii[a_]], ca[ii[b_]]; ok = [(u, v) for u, v in zip(x, y) if u in 'ACGT' and v in 'ACGT']
                q = sum(u != v for u, v in ok) / max(len(ok), 1); row.append(-0.75 * np.log(max(1 - 4 * q / 3, 1e-6)))
            M.append(row + [0.0])
        t = DistanceTreeConstructor().nj(DistanceMatrix([names[i] for i in ii], M)); t.root_at_midpoint(); return t
    def nwk(clade, lab, terminals):
        bl = max(clade.branch_length or 0.0, 0.0)
        if clade.is_terminal(): return f"{clade.name}{{{lab}}}:{bl:.6f}" if terminals else f"{clade.name}:{bl:.6f}"
        inner = ','.join(nwk(c, lab, terminals) for c in clade.clades)
        return f"({inner}){{{lab}}}:{bl:.6f}"
    subs = {tag: nj_species(tag) for tag in SP.values()}
    for terminals, suffix in [(False, 'internal'), (True, 'all')]:
        parts = []
        for tag, t in subs.items():
            lab = 'Test' if tag == 'del' else 'Reference'
            body = ','.join(nwk(c, lab, terminals) for c in t.root.clades)
            parts.append(f"({body}):1.0")            # species stem, unlabelled
        (OUT / f'{g}.{suffix}.nwk').write_text('(' + ','.join(parts) + ');\n')
    # saturation: NG86 dS for 20 random between-species pairs per species pair
    idx = {t: [i for i, x in enumerate(names) if x.startswith(t)] for t in SP.values()}
    for a, b in itertools.combinations(SP.values(), 2):
        for _ in range(20):
            i, j = rng.choice(idx[a]), rng.choice(idx[b])
            try:
                dn, ds = cal_dn_ds(CodonSeq(ca[i]), CodonSeq(ca[j]), method='NG86'); sat.append(dict(gene=g, pair=f'{a}-{b}', dN=float(dn), dS=float(ds)))
            except Exception:
                sat.append(dict(gene=g, pair=f'{a}-{b}', dN=np.nan, dS=np.nan))
    rows.append(dict(gene=g, n_sequences=n, codons=len(ca[0]) // 3, masked_stop_codons=masked))
    print(g, n, len(ca[0]) // 3, masked, flush=True)
pd.DataFrame(rows).to_csv(OUT / 'alignments.csv', index=False)
sat = pd.DataFrame(sat); sat.to_csv(OUT / 'between_species_dS.csv', index=False)
print(sat.groupby('pair')[['dN', 'dS']].median().round(3)); print('dS undefined:', sat.dS.isna().mean().round(3), '| dS>2:', (sat.dS > 2).mean().round(3))
