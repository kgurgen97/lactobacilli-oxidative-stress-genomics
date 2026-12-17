"""Check every panel locus whose Pyrodigal protein covers less than 80% of the reviewed query while most genomes of the
species carry a full-length copy. The locus is aligned at nucleotide level to a full-length copy from the same species
and scored for frame-shifting indels and premature in-frame stop codons."""
import pathlib, pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
S = pathlib.Path(__file__).resolve().parent.parent
h = pd.read_csv(S/'an/panel_uniprot_hits.csv'); h = h[h.query_coverage > 0].copy()
h['med'] = h.groupby(['species', 'query']).query_coverage.transform('median')
_cache = {}
def contig(acc, cid):
    if acc not in _cache: _cache[acc] = {r.id: r.seq for r in SeqIO.parse(S/f'g93/{acc}.fna', 'fasta')}
    return _cache[acc][cid]
def locus(hit, flank=0):
    acc, cid, rng, strand = hit.split('|'); a, b = map(int, rng.split('-')); cs = contig(acc, cid)
    lo, hi = max(0, a - 1 - flank), min(len(cs), b + flank); s = cs[lo:hi]
    return (s.reverse_complement() if strand == '-1' else s), lo == 0 or hi == len(cs), len(cs)
al = PairwiseAligner(mode='local', match_score=2, mismatch_score=-3, open_gap_score=-5, extend_gap_score=-2)
rows = []
for (sp, q), grp in h[h.med >= 0.9].groupby(['species', 'query']):
    bad = grp[grp.query_coverage < 0.8]
    if bad.empty: continue
    ref, _, _ = locus(grp.sort_values(['query_coverage', 'identity'], ascending=False).iloc[0].hit)
    for _, r in bad.iterrows():
        reg, at_end, clen = locus(r.hit, 1500)
        aln = al.align(str(ref), str(reg))[0]
        rs, re_ = aln.aligned[0][0][0], aln.aligned[0][-1][1]; gs, ge = aln.aligned[1][0][0], aln.aligned[1][-1][1]
        shifts = sum(1 for i in range(len(aln.aligned[0]) - 1)
                     if ((aln.aligned[1][i+1][0] - aln.aligned[1][i][1]) - (aln.aligned[0][i+1][0] - aln.aligned[0][i][1])) % 3)
        off = (3 - rs % 3) % 3; g = str(reg[gs + off:ge]); prot = str(Seq(g[:len(g)//3*3]).translate())
        stops = prot[:-1].count('*')
        partial = re_ - rs < len(ref) - 3
        verdict = ('locus incomplete at contig end' if partial and at_end else
                   'premature stop codon' if stops and not shifts else 'frameshift' if shifts else
                   'intact locus, gene start called differently' if re_ - rs >= len(ref) - 3 else 'partial locus')
        rows.append(dict(species=sp, query=q, accession=r.accession, is_focal=r.is_focal, pyrodigal_hit=r.hit, protein_query_coverage=round(r.query_coverage, 3),
                         reference_locus_nt=len(ref), aligned_nt=f'{rs+1}-{re_}', frame_shifting_indels=shifts, premature_stops=stops,
                         first_stop_codon=(prot.find('*') + 1) if stops else '', contig_length=clen, verdict=verdict))
out = pd.DataFrame(rows); out.to_csv(S/'an/partial_loci.csv', index=False)
print(out.drop(columns=['pyrodigal_hit']).to_string())
