"""PHI test on the ten DNA-repair genes and on the background core genes, per species."""
import sys, json, zlib, pathlib, pandas as pd, concurrent.futures as cf
S = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(S/'an'))
from phi import phi_test
from dnds import codon_alignment
def job(x):
    sp, gene, kind, aln = x
    r = phi_test(aln, seed=zlib.crc32(f'{sp}|{gene}'.encode()))
    return dict(species=sp, gene=gene, set=kind, **r)
if __name__ == '__main__':
    jobs = []
    for sp in ['L. delbrueckii', 'L. plantarum', 'L. rhamnosus']:
        for k, v in json.load(open(S/f'an/orth_{sp.split()[1]}.json')).items():
            jobs.append((sp, k.split('|')[1], 'DNA repair', codon_alignment(v['cds'])[1]))
    if 'bg' in sys.argv:
        core = {g['id']: g['repair_gene'] for g in json.load(open(S/'an/bg/core_genes.json'))}
        for key, v in json.load(open(S/'an/bg/core_alignments.json')).items():
            gid, sp = key.split('|')
            if not core[gid]: jobs.append((sp, gid, 'background', v['aln']))
    with cf.ProcessPoolExecutor(10) as ex: rows = list(ex.map(job, jobs, chunksize=4))
    pd.DataFrame(rows).to_csv(S/f"an/bg/phi_{'all' if 'bg' in sys.argv else 'repair'}.csv", index=False)
    print(pd.DataFrame(rows).groupby(['set', 'species']).p.apply(lambda p: f'{(p<0.05).sum()}/{p.notna().sum()}'))
