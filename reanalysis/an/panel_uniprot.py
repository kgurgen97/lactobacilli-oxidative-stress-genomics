"""Re-screen panel components with reviewed UniProtKB/Swiss-Prot queries."""
import pathlib, numpy as np, pandas as pd, pyhmmer, concurrent.futures as cf, warnings
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
S = pathlib.Path(__file__).resolve().parent.parent
M = pd.read_csv(S.parent/'paper1_results/paper1_publication_final/input_manifest_all93.csv')
Q = ['perR','katA','nox','sodA_Ec','gshF','gshA_Ec','gshB_Ec','trxA','trxB','recA','uvrA','uvrB','uvrC','mntH','mntA_Bs','mntB_Bs','mntC_Bs','mntD_Bs',
     'PsaA_Spn','MtsA_Spy','MtsA_Lla','ZnuA_Ec','ZnuA_Bs','AdcA_Spn','TroA_Tpa']
alpha = pyhmmer.easel.Alphabet.amino()
qrec = {q: next(SeqIO.parse(S/f'an/ref/{q}.faa', 'fasta')) for q in Q}
def local_stats(q, t):
    al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load('BLOSUM62')
    al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = 'local'
    a = al.align(q, t)[0]
    qa, ta = a[0], a[1]
    ident = sum(1 for x, y in zip(qa, ta) if x == y and x != '-'); L = sum(1 for x, y in zip(qa, ta) if x != '-' or y != '-')
    qcov = sum(e - s for s, e in a.aligned[0]) / len(q)
    return ident / L, qcov
def genome(acc):
    warnings.filterwarnings('ignore')
    prot = {r.id: str(r.seq) for r in SeqIO.parse(S/f'cds/{acc}.faa', 'fasta')}
    tgt = pyhmmer.easel.TextSequenceBlock([pyhmmer.easel.TextSequence(name=k.encode(), sequence=v) for k, v in prot.items()]).digitize(alpha)
    qs = [pyhmmer.easel.TextSequence(name=q.encode(), sequence=str(qrec[q].seq)).digitize(alpha) for q in Q]
    rows = []
    for q, hits in zip(Q, pyhmmer.hmmer.phmmer(qs, tgt, cpus=1)):
        best = None
        for h in list(hits)[:5]:
            if h.evalue > 1e-5: continue
            n = h.name if isinstance(h.name, str) else h.name.decode()
            i, c = local_stats(str(qrec[q].seq), prot[n])
            if best is None or (i * c) > (best[1] * best[2]): best = (n, i, c, h.evalue)
        rows.append(dict(accession=acc, query=q, uniprot=qrec[q].id.split('|')[1], hit=best[0] if best else '', identity=best[1] if best else 0,
                         query_coverage=best[2] if best else 0, evalue=best[3] if best else np.nan))
    return rows
if __name__ == '__main__':
    with cf.ProcessPoolExecutor(10) as ex:
        rows = [r for rr in ex.map(genome, M.accession) for r in rr]
    d = pd.DataFrame(rows).merge(M[['accession', 'species', 'is_focal']], on='accession')
    d.to_csv(S/'an/panel_uniprot_hits.csv', index=False)
    for thr, (mi, mc) in {'strict 35/70': (0.35, 0.70), 'relaxed 25/65': (0.25, 0.65)}.items():
        d['pass'] = (d.identity >= mi) & (d.query_coverage >= mc)
        print(thr); print(d.groupby(['query', 'species'])['pass'].sum().unstack().to_string())
    print(d.groupby(['query', 'species']).identity.median().unstack().round(3).to_string())
